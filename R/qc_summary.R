# INS-033: moved here from Klonetix_steps/R/03_qc.R (INS-031), unchanged in what it measures.

#' QC thresholds used by qc_summary()
#'
#' Fixed before any dataset was run (INS-031). "look at this" means the number changes what the
#' sample can be used for; "worth knowing" means it does not, but a reader should see it.
#'
#' @return A named list: `no_barcode_look` 0.50 and `no_barcode_note` 0.25 (share of reads with
#'   no barcode); `pattern_look` 0.50 and `pattern_note` 0.25 (share of reads whose barcode
#'   anchor found, but not a barcode); `other_library_look` 0.10 and `other_library_note` 0.02
#'   (share of barcode reads from a library not counted); `reference_look` 0.50 and
#'   `reference_note` 0.80 (share of counted reads on the reference list, flagged when below);
#'   `replicate_r_look` 0.80 (PCR replicate correlation, flagged when below); `shared_note` 0.50
#'   (share of clones the replicates share, flagged when below).
#' @export
qc_thresholds <- function() list(
  no_barcode_look = 0.50, no_barcode_note = 0.25,
  pattern_look = 0.50, pattern_note = 0.25,
  other_library_look = 0.10, other_library_note = 0.02,
  reference_look = 0.50, reference_note = 0.80,
  replicate_r_look = 0.80,
  shared_note = 0.50)

#' Quality control a biologist can act on
#'
#' One table and one plot for the whole run. The table has one row per sample: reads in the
#' files, reads with a barcode and their share, reads counted, clones found, the share on the
#' reference list, the share from a library the experiment did not use (and which one), and
#' how well the PCR replicates agree. A `status` ("look at this", "worth knowing", "few
#' reads", "no problem found") and a `verdict` in plain words, with the number behind it.
#' The plot shows the reads of every sample, coloured by what they turned out to be.
#'
#' Nothing is removed and nothing is changed: removing a sample is your decision, made in the
#' sample sheet with the reason written down. Columns that cannot be filled are left out with
#' one printed line saying why (no FASTQ statistics, no reference list, no other library, no
#' PCR replicates). The share on the reference list is judged on the window every read
#' covers, so short reads are not marked down.
#'
#' PCR replicates are read from `colData(se)$sample` and `$replicate` (set by
#' [add_sample_sheet()], or a trailing `_PCR1`, `_PCR2` in the names). For names that mark
#' replicates another way, pass `replicates`: one value per sample naming the sample it is a
#' replicate of.
#'
#' @param se The count object from [generate_count_matrix()].
#' @param replicates Optional, see Details.
#' @param thresholds Flag thresholds; see [qc_thresholds()]. A partial list changes only the
#'   values it names.
#' @param file Optional path of a plain-text QC report to write: a short summary at the top,
#'   then one block per sample with its numbers and verdict. Open it in any text editor or
#'   send it on. `NULL` (the default) writes nothing.
#' @return An object that prints as the table and the plot: a list with `table` (numbers, one
#'   row per sample), `plot` (a ggplot; its data is the plotted table), `plot_data`, `notes`
#'   (the lines printed while it ran) and `thresholds`.
#' @export
qc_summary <- function(se, replicates = NULL, thresholds = qc_thresholds(), file = NULL) {
  stopifnot(methods::is(se, "SummarizedExperiment"))
  # 0.7.15: the QC checks every FASTQ file and its PCR replicates, so it needs the count object
  # before combine_PCR(); after it every number was 0 and every sample "no problem found"
  if (!is.null(S4Vectors::metadata(se)$combined_from))
    stop("qc_summary() checks every FASTQ file and how its PCR replicates agree, so it needs the ",
         "count object before the PCR replicates are combined: run it on the object from ",
         "add_sample_sheet() (or generate_count_matrix()), not on the one from combine_PCR().", call. = FALSE)
  th <- thresholds
  notes <- character()
  say <- function(...) { x <- paste0(...); notes <<- c(notes, x); message(x) }
  th <- utils::modifyList(qc_thresholds(), as.list(th))
  pct <- function(x) ifelse(is.na(x), "-", sprintf("%.0f%%", 100 * x))
  big <- function(x) format(round(x), big.mark = ",", trim = TRUE, scientific = FALSE)

  m <- SummarizedExperiment::assay(se, "counts")
  cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
  rd <- as.data.frame(SummarizedExperiment::rowData(se), optional = TRUE)
  md <- S4Vectors::metadata(se)
  sn <- colnames(se)
  min_reads <- md$params$min_reads_sample %||% 1000
  has_ref <- isTRUE(md$params$reference) || ("in_reference" %in% names(rd) && any(rd$in_reference %in% TRUE))

  # ---- reads in the files and what happened to them (step 1 statistics) ----------------
  ex <- md$extraction_stats
  has_fastq <- !is.null(ex) && "reads" %in% names(ex)
  per <- data.frame(sample = sn, stringsAsFactors = FALSE)
  if (has_fastq) {
    g <- function(v) if (v %in% names(ex)) as.numeric(ex[[v]]) else rep(0, nrow(ex))
    agg <- function(v) as.numeric(tapply(g(v), ex$sample_name, sum)[sn])
    per$file_reads <- agg("reads")
    per$barcode_reads <- agg("kept")
    per$pattern_break <- agg("failed_pattern")
    per$no_barcode <- pmax(0, per$file_reads - per$barcode_reads - per$pattern_break)
  } else {
    per$file_reads <- NA_real_
    per$barcode_reads <- if ("barcode_reads" %in% names(cd)) as.numeric(cd$barcode_reads) else NA_real_
    per$pattern_break <- NA_real_; per$no_barcode <- NA_real_
    say("No FASTQ statistics in this object (it was counted from a counts table), so reads in the ",
        "files and reads without a barcode are unknown; those columns are left empty.")
  }

  # ---- libraries --------------------------------------------------------------------------
  lr <- md$library_reads
  if (!is.null(lr)) {
    used <- lr[lr$counted, , drop = FALSE]; other <- lr[!lr$counted, , drop = FALSE]
    per$library_reads <- as.numeric(tapply(used$reads, used$sample_name, sum)[sn])
    per$other_reads <- as.numeric(tapply(other$reads, other$sample_name, sum)[sn])
    per$other_reads[is.na(per$other_reads)] <- 0
    per$library_reads[is.na(per$library_reads)] <- 0
    top_other <- if (nrow(other)) {
      o <- other[order(-other$reads), ]; o <- o[!duplicated(o$sample_name), ]
      stats::setNames(o$library, o$sample_name)[sn]
    } else rep(NA_character_, length(sn))
    per$other_library <- unname(top_other)
    libs_used <- unique(used$library)
    if (!is.na(per$barcode_reads[1]) && has_fastq) {
      off <- abs(per$barcode_reads - (per$library_reads + per$other_reads))
      if (any(off > 0, na.rm = TRUE))
        say(sprintf("Reads with a barcode and reads by library differ in %d sample(s) (largest difference %s reads).",
                    sum(off > 0, na.rm = TRUE), big(max(off, na.rm = TRUE))))
    }
    if (is.na(per$barcode_reads[1])) per$barcode_reads <- per$library_reads + per$other_reads
  } else {
    qc <- md$assignment_summary
    per$other_reads <- if (!is.null(qc$other_FP_reads)) as.numeric(qc$other_FP_reads[match(sn, qc$sample_name)]) else 0
    per$library_reads <- per$barcode_reads - per$other_reads
    per$other_library <- NA_character_
    libs_used <- md$params$fp %||% "this experiment's"
    say("This object does not record reads by library (made before Klonetix 0.7.1), so the other library is not named.")
  }
  any_other <- any(per$other_reads > 0)

  # ---- counted, on the reference list ---------------------------------------------------------
  per$counted <- colSums(m)
  per$clones <- colSums(m > 0)
  if (has_ref) {
    onref <- rd$in_reference %in% TRUE
    per$on_reference <- colSums(m[onref, , drop = FALSE])
  } else {
    per$on_reference <- NA_real_
    say("No reference list was used, so the share on the reference list is left out.")
  }

  # ---- PCR replicates -------------------------------------------------------------------------
  if (!is.null(replicates)) {
    stopifnot(length(replicates) == ncol(se))
    cd$sample <- replicates; cd$replicate <- ifelse(duplicated(replicates) | duplicated(replicates, fromLast = TRUE), sn, NA)
    say("PCR replicates taken from the replicates argument: ", sum(!is.na(cd$replicate)), " samples in ",
        length(unique(replicates[!is.na(cd$replicate)])), " groups.")
  }
  rep_ok <- all(c("sample", "replicate") %in% names(cd)) && any(!is.na(cd$replicate))
  per$replicate_r <- NA_real_; per$shared <- NA_real_; per$either <- NA_real_
  if (rep_ok) {
    grp <- split(sn[!is.na(cd$replicate)], cd$sample[!is.na(cd$replicate)])
    grp <- grp[lengths(grp) >= 2]
    if (!length(grp)) rep_ok <- FALSE
    for (gn in names(grp)) {
      cc <- grp[[gn]]; best <- NULL
      # every pair of replicates; the pair that agrees least is reported
      for (pr in utils::combn(cc, 2, simplify = FALSE)) {
        sub <- m[, pr, drop = FALSE]
        both <- sub[, 1] > 0 & sub[, 2] > 0; either <- rowSums(sub) > 0
        l <- log1p(sweep(sub, 2, pmax(colSums(sub), 1), "/") * 1e6)
        r <- if (sum(both) >= 10) suppressWarnings(stats::cor(l[both, 1], l[both, 2])) else NA_real_
        cand <- list(r = r, shared = sum(both), either = sum(either))
        if (is.null(best) || (!is.na(r) && (is.na(best$r) || r < best$r))) best <- cand
      }
      i <- match(cc, per$sample)
      per$replicate_r[i] <- best$r; per$shared[i] <- best$shared; per$either[i] <- best$either
    }
  }
  if (!rep_ok)
    say("No PCR replicates: no two sample names differ only by a trailing _PCR1, _PCR2, ... ",
        "so replicate agreement is left out. If the names mark replicates another way, pass replicates = ",
        "(see ?qc_summary).")

  # ---- shares and verdicts ------------------------------------------------------------------------
  s_bc <- per$barcode_reads / per$file_reads
  s_nob <- per$no_barcode / per$file_reads
  s_pat <- per$pattern_break / per$file_reads
  s_oth <- ifelse(per$barcode_reads > 0, per$other_reads / per$barcode_reads, NA)
  s_ref <- ifelse(per$library_reads > 0, per$on_reference / per$library_reads, NA)
  s_shr <- ifelse(per$either > 0, per$shared / per$either, NA)
  libname <- function(x) ifelse(is.na(x), "another", ifelse(x == "mCh", "mCherry", x))

  verdict <- character(nrow(per)); status <- character(nrow(per))
  for (i in seq_len(nrow(per))) {
    look <- character(); note <- character()
    add <- function(v, look_at, note_at, text, high = TRUE) {
      if (is.na(v)) return()
      hit_look <- if (high) v >= look_at else v < look_at
      hit_note <- if (is.null(note_at)) FALSE else if (high) v >= note_at else v < note_at
      if (hit_look) look <<- c(look, text) else if (hit_note) note <<- c(note, text)
    }
    add(s_nob[i], th$no_barcode_look, th$no_barcode_note, sprintf("%s of reads carry no barcode", pct(s_nob[i])))
    add(s_pat[i], th$pattern_look, th$pattern_note,
        sprintf("%s of reads have the anchor but no barcode after it (fits no library pattern)", pct(s_pat[i])))
    add(s_oth[i], th$other_library_look, th$other_library_note,
        sprintf("%s of barcode reads are from the %s library", pct(s_oth[i]), libname(per$other_library[i])))
    add(s_ref[i], th$reference_look, th$reference_note,
        sprintf("only %s of barcode reads are on the reference list", pct(s_ref[i])), high = FALSE)
    add(per$replicate_r[i], th$replicate_r_look, NULL,
        sprintf("PCR replicates disagree on clone sizes (correlation %.2f)", per$replicate_r[i]), high = FALSE)
    if (!is.na(s_shr[i]) && s_shr[i] < th$shared_note)
      note <- c(note, sprintf("replicates share only %s of their clones (%s of %s)", pct(s_shr[i]),
                              big(per$shared[i]), big(per$either[i])))
    low <- per$counted[i] < min_reads
    if (low) {
      status[i] <- "few reads"
      verdict[i] <- paste0(sprintf("Few reads: %s reads counted (fewer than %s); kept, marked as low",
                                   big(per$counted[i]), big(min_reads)),
                           if (length(c(look, note))) paste0("; also ", paste(c(look, note), collapse = "; ")) else "")
    } else if (length(look)) {
      status[i] <- "look at this"
      verdict[i] <- paste0(toupper(substring(look[1], 1, 1)), substring(paste(c(look, note), collapse = "; "), 2))
    } else if (length(note)) {
      status[i] <- "worth knowing"
      verdict[i] <- paste0(toupper(substring(note[1], 1, 1)), substring(paste(note, collapse = "; "), 2))
    } else {
      status[i] <- "no problem found"
      verdict[i] <- paste0("No problem found: ",
                           paste(c(if (!is.na(s_bc[i])) sprintf("%s of reads gave a barcode", pct(s_bc[i])),
                                   if (!is.na(s_ref[i])) sprintf("%s on the reference list", pct(s_ref[i])),
                                   sprintf("%s clones", big(per$clones[i]))), collapse = ", "))
    }
  }

  # ---- the table ----------------------------------------------------------------------------------
  tab <- data.frame(sample = per$sample,
                    "reads in the files" = per$file_reads,
                    "reads with a barcode" = per$barcode_reads,
                    "share with a barcode" = s_bc,
                    "reads counted" = per$counted,
                    "clones found" = per$clones,
                    "on the reference list" = s_ref,
                    "from another library" = s_oth,
                    "other library" = ifelse(per$other_reads > 0, libname(per$other_library), ""),
                    "replicate agreement" = per$replicate_r,
                    "clones shared by replicates" = per$shared,
                    "clones in either replicate" = per$either,
                    status = status, verdict = verdict,
                    check.names = FALSE, stringsAsFactors = FALSE)
  if (!has_fastq) tab[c("reads in the files", "share with a barcode")] <- NULL
  if (!has_ref) tab["on the reference list"] <- NULL
  if (!any_other) {
    tab[c("from another library", "other library")] <- NULL
    say("No barcode reads from another library in any sample.")
  }
  if (!rep_ok) tab[c("replicate agreement", "clones shared by replicates", "clones in either replicate")] <- NULL

  n_look <- sum(status == "look at this"); n_low <- sum(status == "few reads"); n_note <- sum(status == "worth knowing")
  say(sprintf("%d sample(s): %d to look at, %d with few reads, %d worth knowing about, %d with no problem found. Nothing was removed.",
              nrow(tab), n_look, n_low, n_note, sum(status == "no problem found")))

  # ---- the plot -----------------------------------------------------------------------------------
  parts <- if (has_fastq) {
    list("no barcode found" = per$no_barcode,
         "anchor found, but not a barcode" = per$pattern_break,
         "barcode of another library (not counted)" = per$other_reads)
  } else list("barcode of another library (not counted)" = per$other_reads)
  if (has_ref) {
    parts[["barcode not on the reference list"]] <- pmax(0, per$library_reads - per$on_reference)
    parts[["barcode on the reference list"]] <- per$on_reference
  } else {
    parts[["barcode not counted"]] <- pmax(0, per$library_reads - per$counted)
    parts[["barcode counted"]] <- per$counted
  }
  cols <- c("no barcode found" = "#7F7F7F", "anchor found, but not a barcode" = "#E69F00",
            "barcode of another library (not counted)" = "#D7191C", "barcode not on the reference list" = "#9ECAE1",
            "barcode on the reference list" = "#08519C", "barcode not counted" = "#9ECAE1", "barcode counted" = "#08519C")
  mark <- ifelse(status == "look at this", "(!) ", ifelse(status == "few reads", "(few reads) ", ""))
  lab <- paste0(mark, per$sample)
  pd <- do.call(rbind, lapply(names(parts), function(k)
    data.frame(sample = per$sample, label = lab, what = k, reads = parts[[k]], stringsAsFactors = FALSE)))
  tot <- tapply(pd$reads, pd$sample, sum)
  pd$share <- ifelse(tot[pd$sample] > 0, 100 * pd$reads / tot[pd$sample], 0)
  pd$what <- factor(pd$what, levels = rev(names(parts)))
  pd$label <- factor(pd$label, levels = rev(lab))
  long <- rbind(transform(pd, panel = "reads", value = reads),
                transform(pd, panel = "share of reads (%)", value = share))
  long$panel <- factor(long$panel, levels = c("reads", "share of reads (%)"))
  p <- ggplot2::ggplot(long, ggplot2::aes(x = value, y = label, fill = what)) +
    ggplot2::geom_col(width = 0.8) +
    ggplot2::facet_grid(. ~ panel, scales = "free_x") +
    ggplot2::scale_fill_manual(values = cols[names(parts)], breaks = names(parts)) +
    ggplot2::scale_x_continuous(labels = scales::label_comma(), expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::labs(title = "Reads per sample, by what they turned out to be", x = NULL, y = NULL, fill = NULL,
                  caption = paste0("(!) = look at this; (few reads) = fewer than ", big(min_reads),
                                   " reads counted. Nothing has been removed.",
                                   if (!has_fastq) "\nNo FASTQ statistics: only reads with a barcode are drawn." else "")) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(legend.position = "top", axis.text.y = ggplot2::element_text(colour = "black", size = 7),
                   axis.text.x = ggplot2::element_text(colour = "black"),
                   plot.caption = ggplot2::element_text(colour = "black", hjust = 0),
                   strip.text = ggplot2::element_text(colour = "black")) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2, reverse = FALSE))

  out <- structure(list(table = tab, plot = p, plot_data = pd[, c("sample", "what", "reads", "share")],
                        notes = notes, thresholds = th), class = "klonetix_qc_summary")
  if (!is.null(file)) {
    writeLines(.qc_report_text(out, per, libs_used), file)
    message("QC report written: ", file)
  }
  out
}

# INS-034 Part E: the QC as a plain-text file a user can open and send on.
.qc_report_text <- function(x, per, libs_used) {
  tab <- x$table; ft <- format_qc_table(tab)
  big <- function(v) ifelse(is.na(v), "-", format(round(v), big.mark = ",", trim = TRUE, scientific = FALSE))
  pct <- function(a, b) ifelse(is.na(a) | is.na(b) | b == 0, "-",
                              ifelse(a > 0 & a / b < 0.001, "<0.1%", sprintf("%.1f%%", 100 * a / b)))
  st <- tab$status
  line <- strrep("=", 72)
  hdr <- c("Klonetix QC report",
           sprintf("Written %s with Klonetix %s.", format(Sys.time(), "%Y-%m-%d %H:%M"),
                   as.character(utils::packageVersion("Klonetix"))),
           line, "SUMMARY", "",
           sprintf("Samples: %d. Look at: %d. Few reads: %d. Worth knowing: %d. No problem found: %d.",
                   nrow(tab), sum(st == "look at this"), sum(st == "few reads"), sum(st == "worth knowing"),
                   sum(st == "no problem found")),
           if (!all(is.na(per$file_reads)))
             sprintf("Reads in the files: %s. Reads with a barcode: %s (%s). Reads counted: %s.",
                     big(sum(per$file_reads)), big(sum(per$barcode_reads)),
                     pct(sum(per$barcode_reads), sum(per$file_reads)), big(sum(per$counted)))
           else sprintf("Reads counted: %s.", big(sum(per$counted))),
           sprintf("Library counted: %s.", paste(.lib_words(libs_used), collapse = ", ")),
           "Nothing was removed.", "")
  flag <- st != "no problem found"
  hdr <- c(hdr, if (any(flag)) c("Samples flagged, and why:",
                                 sprintf("  %-*s  %s", max(nchar(tab$sample[flag])), tab$sample[flag], tab$verdict[flag]))
                else "No problem found in any sample.", "")
  row <- function(lab, val) sprintf("  %-36s %s", paste0(lab, ":"), val)
  blocks <- lapply(seq_len(nrow(tab)), function(i) {
    c(line, tab$sample[i], "",
      row("Verdict", if (startsWith(tolower(tab$verdict[i]), tab$status[i])) tab$verdict[i]
                     else paste0(tab$status[i], ": ", tab$verdict[i])),
      if (!is.na(per$file_reads[i])) c(
        row("Reads in the files", big(per$file_reads[i])),
        row("Reads with a barcode", sprintf("%s (%s)", big(per$barcode_reads[i]), pct(per$barcode_reads[i], per$file_reads[i]))),
        row("No barcode found", sprintf("%s (%s)", big(per$no_barcode[i]), pct(per$no_barcode[i], per$file_reads[i]))),
        row("Anchor found, but not a barcode", sprintf("%s (%s)", big(per$pattern_break[i]), pct(per$pattern_break[i], per$file_reads[i])))),
      if (isTRUE(per$other_reads[i] > 0))
        row("From another library", sprintf("%s (%s of barcode reads, %s)", big(per$other_reads[i]),
                                            pct(per$other_reads[i], per$barcode_reads[i]),
                                            .lib_words(if (is.na(per$other_library[i])) "another" else per$other_library[i]))),
      row("Reads counted", big(per$counted[i])),
      row("Clones found", big(per$clones[i])),
      if ("on the reference list" %in% names(tab)) row("On the reference list", ft[["on the reference list"]][i]),
      if ("replicate agreement" %in% names(tab) && !is.na(tab[["replicate agreement"]][i]))
        row("PCR replicate agreement", sprintf("%s (clones in both PCRs: %s of %s)", ft[["replicate agreement"]][i],
                                               big(per$shared[i]), big(per$either[i]))),
      "")
  })
  c(hdr, unlist(blocks), line,
    "What the numbers mean",
    "  No barcode found: the read does not hold the anchor (the vector sequence just before the",
    "    barcode), or is too short, or holds an N.",
    "  Anchor found, but not a barcode: the read has the anchor, but the sequence after it breaks",
    "    the fixed pattern of strong (G or C) and weak (A or T) bases of every SPLINTR library at",
    "    more than 2 positions, or fits two libraries equally well. A sequencing error changes 1",
    "    or 2 bases, not more, so these are not barcodes with errors but other DNA (for example",
    "    PCR artefacts). They are dropped.",
    "  Barcode of another library: reads whose barcode has the pattern of a library that is not",
    "    counted (here a library with under 5% of the barcode reads). These are never compared",
    "    with the reference list, so they are not in the two reference classes.",
    "  On the reference list: share of counted reads on a barcode in the reference list.",
    "  PCR replicate agreement: correlation of clone sizes (log CPM) between the PCRs of one",
    "    sample; 1 means identical. When a sample has more than two PCRs, the pair that agrees",
    "    least is shown.")
}

#' @export
print.klonetix_qc_summary <- function(x, ...) {
  ft <- format_qc_table(x$table)
  show <- setdiff(names(ft), c("verdict", "clones in either replicate"))
  old <- options(width = max(getOption("width"), 200)); on.exit(options(old))
  print(ft[, show, drop = FALSE], row.names = FALSE, right = FALSE)
  flag <- ft$status != "no problem found"
  if (any(flag)) {
    cat("\nSamples flagged, and why:\n")
    w <- max(nchar(ft$sample[flag]))
    cat(sprintf("  %-*s  %s", w, ft$sample[flag], ft$verdict[flag]), sep = "\n")
  } else cat("\nNo problem found in any sample.\n")
  print(x$plot)
  invisible(x)
}

#' The QC table as it prints
#'
#' Shares as percentages (`<1%` for small non-zero shares), reads with thousands separators.
#' The table in [qc_summary()] keeps the numbers.
#' @param tab The `table` element of [qc_summary()].
#' @return A data.frame of text.
#' @noRd
format_qc_table <- function(tab) {
  out <- tab
  for (k in names(out)) {
    v <- out[[k]]
    if (k %in% c("share with a barcode", "on the reference list", "from another library"))
      out[[k]] <- ifelse(is.na(v), "-", ifelse(v > 0 & v < 0.005, "<1%", sprintf("%.0f%%", 100 * v)))
    else if (k == "replicate agreement") out[[k]] <- ifelse(is.na(v), "-", sprintf("%.2f", v))
    else if (is.numeric(v)) out[[k]] <- ifelse(is.na(v), "-", format(v, big.mark = ",", trim = TRUE, scientific = FALSE))
  }
  out
}

