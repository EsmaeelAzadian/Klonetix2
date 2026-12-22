# Barcode assignment: reference first -> Starcode -> reference-free
#
# Input `frag`: data.table(sample_name, seq, end, FP, count), all fragments
# already >= barcode_length L (windows) and in R1 orientation.
#
# Labels (rowData$assignment and metadata$assignment_summary):
# Every comparison uses the same L-bp window of each read (its first L bases, or its
# last L for reads that cover only the barcode's 3' end): INS-029.
#
#   ref_exact               full-length read identical to a reference barcode
#   ref_unique_partial      any other read whose window matches exactly one reference
#                           entry's window
#   ref_ambiguous_resolved  window shared by several references, only one
#                           (or a known mix) of which is seen elsewhere in the data
#   ref_ambiguous           window shared by several references, unresolved
#   starcode_merged         read not in the reference, merged by Starcode into a
#                           reference-assigned parent or a shared (ambiguous) reference
#                           window (sequencing/PCR error copy)
#   ref_mismatch            cluster with no reference parent that differs from exactly
#                           one reference barcode by <= starcode_distance bases; a barcode
#                           seen only this way must pass the de novo thresholds
#   de_novo                 Starcode cluster with no reference parent, kept
#   dropped                 de novo cluster rejected (only when accept_rule = "read_count")
#   satellite_merged        de novo cluster that is an error copy of a much larger
#                           clone (see .find_satellites), merged into it
#
# accept_rule (INS-009 Part B) decides what it takes for a barcode to be kept.
#
#   "structure"  (the default since 0.5.0) A barcode is accepted if it has the
#                structure the spec requires, is not an error copy of a much more
#                abundant barcode in the same sample, and passes the technology's
#                rules. Read count alone NEVER removes it. A barcode outside the
#                reference library is flagged and kept when it is seen in two or more
#                libraries, and removed (not_in_reference) when it is seen in one only,
#                under outside_reference = "reject" (the default; section 6a).
#
#   "read_count" The pre-0.5.0 behaviour: a de novo barcode must clear
#                min_reads_denovo reads and appear in min_samples_denovo columns (libraries, not biological samples),
#                or it is dropped. Kept so old analyses can be reproduced exactly.
#
# Why the default changed. The old rule discarded a barcode for being rare, and
# rarity is what a small clone looks like. INS-008 measured the cost against two
# other counters on simulated data with known truth: recall 0.60-0.66 where
# CellBarcode and genBaRcode reached about 1.00, and Shannon diversity understated
# by 9 to 84 units. Three independent groups -- CARLIN (Bowling 2020 p24), DEBRA
# (Akimov 2020) and LARRY -- replaced a fixed read cutoff with something derived
# from the data or the error model. None of them kept a constant.

.assign_barcodes <- function(frag, ref = NULL, L = 60,
                             use_starcode = TRUE, starcode_distance = 2,
                             starcode_algorithm = "message_passing", starcode_ratio = 5,
                             resolve_ambiguous = TRUE,
                             accept_rule = c("structure", "read_count"),
                             min_reads_denovo = 10, min_samples_denovo = 2,
                             satellite_ratio = 0.01, satellite_distance = "auto",
                             satellite_scope = c("de_novo", "all"),
                             outside_reference = c("reject", "flag"),
                             threads = 1) {
  accept_rule <- match.arg(accept_rule)
  satellite_scope <- match.arg(satellite_scope)
  outside_reference <- match.arg(outside_reference)
  n5 <- frag[end == "5p", sum(count)]
  n3 <- frag[end == "3p", sum(count)]
  win_end <- if (n3 > n5) "3p" else "5p"

  uf <- frag[, list(count = sum(count)), by = c("seq", "end", "FP")]
  uf[, len := nchar(seq)]
  uf[, cls := ifelse(end == "full", win_end, end)]
  uf[, win := ifelse(cls == "5p", substr(seq, 1, L), substr(seq, len - L + 1L, len))]
  uf[, `:=`(ref_name = NA_character_, ref_seq = NA_character_, type = NA_character_)]

  # ---- 1. reference matching, on the window --------------------------------
  # INS-029. Every comparison in this function is made on the same L-bp window: the
  # reference match here, Starcode, the near-reference step, de novo naming and the
  # satellite test. Before 0.6.1 a read was matched on its whole observed length (a 48 bp
  # read against the reference's first 48 bp, a full read against the whole entry), while
  # Starcode and the satellites worked on L-bp windows and on ids of mixed lengths. The
  # satellite test then compared only ids of equal length, so on 75 bp reads (44 bp
  # windows) a 44 bp de novo error copy was never compared with its 60 bp reference
  # parent: on GSE161662, 2,744 such copies stayed as separate clones (INS-028).
  # The price of one length is stated, not hidden: reference entries that share their
  # first (or last) L bases cannot be told apart by any read at this length, and
  # generate_count_matrix() prints how many there are.
  if (!is.null(ref)) {
    RL <- nchar(ref$ref_seq)
    for (e in unique(uf$cls)) {
      key <- if (e == "5p") substr(ref$ref_seq, 1, L) else substr(ref$ref_seq, RL - L + 1L, RL)
      rows <- which(uf$cls == e)
      # only reference entries long enough for the window and actually observed
      keep <- RL >= L & key %in% uf$win[rows]
      if (!any(keep)) next
      idx <- data.table::data.table(kseq = key[keep], ref_name = ref$ref_name[keep], ref_seq = ref$ref_seq[keep])[
        , list(n = .N, ref_name = paste(ref_name, collapse = "|"), ref_seq = ref_seq[1]), by = "kseq"]
      mm <- match(uf$win[rows], idx$kseq)
      ok <- !is.na(mm)
      if (!any(ok)) next
      rr <- rows[ok]; ii <- mm[ok]
      uni <- idx$n[ii] == 1
      # the label says what the read is: a full-length read identical to its entry is
      # ref_exact, anything else assigned through its window is ref_unique_partial
      uf[rr[uni], `:=`(ref_name = idx$ref_name[ii[uni]], ref_seq = idx$ref_seq[ii[uni]])]
      uf[rr[uni], type := ifelse(end == "full" & seq == ref_seq, "ref_exact", "ref_unique_partial")]
      uf[rr[!uni], `:=`(ref_name = idx$ref_name[ii[!uni]], type = "ref_ambiguous")]
    }
  }

  # ---- 2. resolve ambiguous windows ------------------------------------------
  # weights table: one row per (fragment, target) with a weight (split reads)
  split_rows <- NULL
  if (resolve_ambiguous && any(uf$type == "ref_ambiguous", na.rm = TRUE)) {
    seen <- uf[type %in% c("ref_exact", "ref_unique_partial"), list(n = sum(count)), by = c("ref_name", "ref_seq")]
    amb <- which(uf$type == "ref_ambiguous")
    # one decision per candidate set (every fragment of one window has the same set)
    for (cs in unique(uf$ref_name[amb])) {
      ii <- amb[uf$ref_name[amb] == cs]
      cand <- strsplit(cs, "|", fixed = TRUE)[[1]]
      s <- seen[ref_name %in% cand]
      if (nrow(s) == 1) {
        uf[ii, `:=`(ref_name = s$ref_name, ref_seq = s$ref_seq, type = "ref_ambiguous_resolved")]
      } else if (nrow(s) > 1) {
        split_rows <- rbind(split_rows, data.table::data.table(
          seq = rep(uf$seq[ii], each = nrow(s)), end = rep(uf$end[ii], each = nrow(s)),
          FP = rep(uf$FP[ii], each = nrow(s)), cls = rep(uf$cls[ii], each = nrow(s)),
          win = rep(uf$win[ii], each = nrow(s)),
          ref_name = rep(s$ref_name, length(ii)), ref_seq = rep(s$ref_seq, length(ii)),
          w = rep(s$n / sum(s$n), length(ii)), type = "ref_ambiguous_resolved"))
        uf[ii, type := "ref_ambiguous_resolved"]
      }
    }
  }

  # ---- 3. Starcode on windows (pooled over all samples) --------------------
  W <- uf[, list(count = sum(count)), by = c("cls", "win")]
  if (use_starcode) {
    cl <- data.table::rbindlist(lapply(split(W, W$cls), function(w) {
      res <- .run_starcode(w$win, w$count, distance = starcode_distance,
                           algorithm = starcode_algorithm, ratio = starcode_ratio, threads = threads)
      res[, cls := w$cls[1]]
      res
    }))
    data.table::setnames(cl, "seq", "win")
  } else {
    cl <- W[, list(cls, win, centroid = win)]
  }
  W <- merge(W, cl, by = c("cls", "win"), all.x = TRUE)
  W[is.na(centroid), centroid := win]

  # window -> reference parent (most reads among reference-assigned fragments)
  wref <- uf[!is.na(ref_seq) & type != "ref_ambiguous",
             list(n = sum(count)), by = c("cls", "win", "ref_name", "ref_seq")][
               order(-n)][!duplicated(paste(cls, win))]
  W[wref, `:=`(own_ref = i.ref_name, own_ref_seq = i.ref_seq), on = c("cls", "win")]
  W[wref, `:=`(cen_ref = i.ref_name, cen_ref_seq = i.ref_seq), on = c(cls = "cls", centroid = "win")]
  # INS-029 (the second leak of INS-028): a window that several reference entries share is
  # a parent too. An error copy that clusters under it joins that row (named by the shared
  # window) instead of becoming a de novo clone; when the shared window was split between
  # its candidates by the reads seen elsewhere, the copy is split the same way.
  wamb <- uf[type == "ref_ambiguous" | (type == "ref_ambiguous_resolved" & is.na(ref_seq)),
             list(n = sum(count)), by = c("cls", "win", "ref_name")][order(-n)][!duplicated(paste(cls, win))]
  W[wamb, cen_amb := i.ref_name, on = c(cls = "cls", centroid = "win")]
  uf[, amb_win := NA_character_]

  un <- which(is.na(uf$type))
  if (length(un)) {
    wi <- match(paste(uf$cls[un], uf$win[un]), paste(W$cls, W$win))
    own <- W$own_ref[wi]; cen <- W$cen_ref[wi]; camb <- W$cen_amb[wi]
    use_own <- !is.na(own); use_cen <- is.na(own) & !is.na(cen)
    use_amb <- !use_own & !use_cen & !is.na(camb)
    uf[un[use_own], `:=`(ref_name = own[use_own], ref_seq = W$own_ref_seq[wi][use_own], type = "starcode_merged")]
    uf[un[use_cen], `:=`(ref_name = cen[use_cen], ref_seq = W$cen_ref_seq[wi][use_cen], type = "starcode_merged")]
    uf[un[use_amb], `:=`(ref_name = camb[use_amb], amb_win = W$centroid[wi][use_amb], type = "starcode_merged")]
    if (any(use_amb) && !is.null(split_rows)) {
      # copies of a window whose reads were split: split the copy with the same weights
      sw <- unique(split_rows[, list(cls, win, ref_name, ref_seq, w)])
      cp <- uf[un[use_amb], list(seq, end, FP, cls, win = amb_win)]
      cp <- merge(cp, sw, by = c("cls", "win"), allow.cartesian = TRUE)
      if (nrow(cp)) split_rows <- rbind(split_rows, cp[, list(seq, end, FP, cls, win, ref_name, ref_seq, w,
                                                              type = "starcode_merged")])
    }
    dn <- un[!use_own & !use_cen & !use_amb]
    uf[dn, `:=`(ref_name = NA_character_, ref_seq = NA_character_, type = "de_novo",
                denovo_seq = W$centroid[wi][!use_own & !use_cen & !use_amb])]
    # a cluster with no reference parent may still be a variant of one
    # reference barcode (a base differs from the library entry): assign it when
    # exactly one reference window lies within `starcode_distance` mismatches
    if (!is.null(ref) && length(dn) && starcode_distance > 0) {
      cen <- unique(uf[dn, c("cls", "denovo_seq")])
      near <- data.table::rbindlist(lapply(split(cen, cen$cls), function(cc) {
        e <- cc$cls[1]
        rw <- if (e == "5p") substr(ref$ref_seq, 1, L) else substr(ref$ref_seq, RL - L + 1L, RL)
        .near_reference(cc$denovo_seq, rw, ref, d = starcode_distance)[, cls := e]
      }))
      if (nrow(near)) {
        k <- match(paste(uf$cls[dn], uf$denovo_seq[dn]), paste(near$cls, near$query))
        hit <- !is.na(k)
        uf[dn[hit], `:=`(ref_name = near$ref_name[k[hit]], ref_seq = near$ref_seq[k[hit]], type = "ref_mismatch",
                         denovo_seq = NA_character_)]
      }
    }
  }
  if (!"denovo_seq" %in% names(uf)) uf[, denovo_seq := NA_character_]
  # A de novo cluster is named by its Starcode centroid, the L-bp window (INS-029). Before
  # 0.6.1 it took the name of its most common full-length member when it had one, so one
  # run held de novo ids of two lengths and the satellite test could not compare them.

  # ---- 4. barcode ids --------------------------------------------------------
  # An unresolved ambiguous read is named by its reference WINDOW (the first or last L
  # bases, which every candidate reference barcode shares), not by the raw fragment.
  # Before 0.5.3 it was named by `seq`, the whole extracted fragment, so reads of 44,
  # 45, ... 54 bp from one clone became one row per read length (INS-021: one GSE246611
  # clone of about a million reads split over 11 rows). The window is the canonical
  # sequence: it is what was matched, and it is the same for every read length.
  uf[, barcode_id := data.table::fcase(
    !is.na(ref_seq), ref_seq,
    type == "ref_ambiguous", win,         # unresolved: one row per shared reference window
    !is.na(amb_win), amb_win,             # error copy of an unresolved shared window
    type == "de_novo", denovo_seq,
    default = seq)]

  map <- uf[, list(seq, end, FP, cls, barcode_id, ref_name, type, w = 1)]
  if (!is.null(split_rows)) {
    sk <- paste(split_rows$seq, split_rows$end, split_rows$FP)
    map <- map[!paste(seq, end, FP) %in% sk]
    map <- rbind(map, split_rows[, list(seq, end, FP, cls, barcode_id = ref_seq, ref_name, type, w)])
  }

  long <- merge(frag, map, by = c("seq", "end", "FP"), allow.cartesian = TRUE)
  long[, count := count * w]

  # the L-bp window of every row, per read end: what the satellite test compares
  # (a reference row is named by its whole entry, so its window is cut from that)
  keys <- unique(long[, list(barcode_id, cls)])
  keys[, win := ifelse(nchar(barcode_id) == L, barcode_id,
                       ifelse(cls == "5p", substr(barcode_id, 1, L),
                              substr(barcode_id, nchar(barcode_id) - L + 1L, nchar(barcode_id))))]
  keys <- unique(keys)

  # ---- 5. de novo thresholds ----------------------------------------------
  #
  # Under accept_rule = "structure" nothing is dropped or flagged here. Until 0.7.0 the
  # barcodes below these thresholds were flagged "low_support", but no function ever read
  # the flag (INS-027/INS-030), so it was removed: the support record (reads, samples,
  # PCR replicates) carries the same evidence for anyone who wants to demand more.
  only_mismatch <- character()
  if (any(long$type == "de_novo")) {
    dn_stats <- long[type == "de_novo", list(reads = sum(count), n_cols = data.table::uniqueN(sample_name[count > 0])),
                     by = barcode_id]
    bad <- dn_stats[reads < min_reads_denovo | n_cols < min_samples_denovo, barcode_id]
    if (identical(accept_rule, "read_count")) long[type == "de_novo" & barcode_id %in% bad, type := "dropped"]
  }
  # A reference barcode seen only through mismatched reads (never exactly, in any
  # sample) is no better evidenced than a de novo one: in a dense library an
  # error copy of one clone can sit one base from another library entry. That is a
  # real worry, but it is an argument about EVIDENCE, not about read count, so
  # under "structure" it becomes a flag rather than a deletion.
  if (any(long$type == "ref_mismatch")) {
    mm_stats <- long[, list(only_mm = all(type == "ref_mismatch"), reads = sum(count),
                            n_cols = data.table::uniqueN(sample_name[count > 0])), by = barcode_id][only_mm == TRUE]
    only_mismatch <- mm_stats$barcode_id
    bad <- mm_stats[reads < min_reads_denovo | n_cols < min_samples_denovo, barcode_id]
    if (identical(accept_rule, "read_count")) long[type == "ref_mismatch" & barcode_id %in% bad, type := "dropped"]
  }

  # ---- 6. satellites ------------------------------------------------------------
  n_sat <- 0L
  if (!is.null(satellite_ratio) && satellite_ratio > 0 &&
      (any(long$type == "de_novo") || identical(satellite_scope, "all"))) {
    sat <- .find_satellites(long, ratio = satellite_ratio, max_d = satellite_distance,
                            scope = satellite_scope, keys = keys, L = L)
    if (!is.null(sat) && nrow(sat)) {
      n_sat <- nrow(sat)
      pref <- long[barcode_id %in% sat$parent & !is.na(ref_name), list(ref_name = ref_name[1]), by = barcode_id]
      sat[, ref_name := pref$ref_name[match(parent, pref$barcode_id)]]
      i <- match(long$barcode_id, sat$child); h <- which(!is.na(i))
      long[h, `:=`(barcode_id = sat$parent[i[h]], ref_name = sat$ref_name[i[h]], type = "satellite_merged")]
      i <- match(uf$barcode_id, sat$child); h <- which(!is.na(i))
      uf[h, `:=`(barcode_id = sat$parent[i[h]], ref_name = sat$ref_name[i[h]], type = "satellite_merged")]
    }
  }

  # ---- 6a. a barcode outside an enumerated reference library (INS-010 B1) -----
  #
  # When a reference library is supplied, the library IS part of the structure: SPLINTR's
  # published library enumerates 2,168,055 sixty-base barcodes, so a window matching none
  # of them -- not exactly, not partially, and not within starcode_distance -- is not a
  # rare clone. It is a misread.
  #
  # INS-009 accepted these and only flagged them, and that single choice is what took the
  # nine Atlas studies from 149,339 barcodes to 4,451,544. Measured in INS-010 Part A: of
  # the 1,368,243 barcodes GSE186303 gained, 5 matched a reference 44-bp prefix, 99.7%
  # held exactly one read, and 99.97% failed the PCR-replicate check. A read carrying four
  # sequencing errors still has the anchor, the window length and the S/W pattern, and
  # sits too far from any real barcode for Starcode at distance 3 to reach it, so nothing
  # else in the pipeline could catch it.
  #
  # This is a STRUCTURE test, not a read-count test: the rule "read count alone never
  # removes a barcode" still holds. A barcode in the library is kept however few reads it
  # has. Reference-free data is untouched, which is why the simulation benchmark never
  # exercised this rule -- and why its recall gain survives the fix.
  # Rejection requires BOTH: outside the library AND seen only once, in one library.
  #
  # A blanket reject was wrong, and KloneBase's own curation says why. GSE186304's notes
  # (19 Nov 2026) record 524 mCherry barcodes that match no SPLINTR reference "even as
  # 44-bp prefixes", carry 4.3% of the reads, and are present in 14-16 of 16 mice at
  # similar levels -- real clones of the transplanted pool that are simply missing from the
  # published library. Rejecting everything outside the reference deletes them, and the
  # test suite caught the same thing from the other side: recall of detectable true clones
  # fell from 0.98 to 0.949 on simulated referenced data.
  #
  # So the test is independent observation, not abundance. A barcode outside the library is
  # kept and flagged when it appears in more than one library (a second PCR replicate or a
  # second sample), because a sequencing error does not repeat itself in an independent
  # library. It is rejected when its entire existence is one read in one library.
  #
  # This stays a structure-and-evidence test rather than a read cutoff: a barcode seen once
  # in each of two replicates (2 reads) is kept, while 50 reads confined to a single
  # library are not enough. Part A measured the separation -- across the nine studies
  # 93.1% to 99.97% of the barcodes INS-009 gained appear in only one of two replicates.
  not_in_reference <- character()
  # 0.7.15: with one library in the run, "seen in a second library" cannot be tested, and the
  # rule removed every barcode not on the list, whatever its size. Such barcodes are kept and
  # flagged (in_reference = FALSE) instead, and the run says so.
  one_library <- data.table::uniqueN(long$sample_name) < 2L
  if (!is.null(ref) && identical(outside_reference, "reject") && one_library &&
      any(long$type == "de_novo"))
    message("Only one library (FASTQ file) in this run, so a barcode not on the reference list cannot be checked in a ",
            "second library: these barcodes are kept and marked in_reference = FALSE. Count all libraries of the ",
            "experiment together to remove the error copies among them.")
  if (!is.null(ref) && identical(outside_reference, "reject") && !one_library) {
    cand <- long[type == "de_novo",
                 list(n_cols = data.table::uniqueN(sample_name[count > 0])),
                 by = barcode_id]
    nir <- cand[n_cols < 2L, barcode_id]
    if (length(nir)) {
      not_in_reference <- nir
      long[type == "de_novo" & barcode_id %in% nir, type := "not_in_reference"]
    }
  }

  list(long = long, fragments = uf, window_end = win_end, L = L, n_satellites = n_sat,
       accept_rule = accept_rule,
       not_in_reference = not_in_reference, outside_reference = outside_reference,
       only_mismatch = setdiff(only_mismatch, unique(long[type == "dropped", barcode_id])))
}

# De novo barcodes that are error copies of a much larger clone. Sequencing
# and PCR artefacts (runs of one base, errors near the read end) can put a
# copy of a large clone more mismatches away than Starcode's distance; with
# millions of reads such copies pass the de novo thresholds. A de novo barcode
# is a satellite when another barcode's L-bp window lies within `max_d`
# mismatches of its own ("auto": L / 6) and, in every sample where the copy is seen,
# the parent is seen too with at least 1 / ratio times its reads (+5 reads of
# slack). Two genuine clones meeting both conditions are very unlikely.
#
# `scope` decides which barcodes may be CHILDREN.
#
#   "de_novo"  (the conservative default) Only barcodes with no reference parent. A
#              reference entry is trusted: it is a sequence the library is known to
#              contain.
#
#   "all"      Any barcode, reference entry included. This matters for SHORT barcodes
#              and nothing else. CellTag v1's barcode is 8 bp, so there are 65,536
#              possible sequences and a 2,000-entry library fills 3% of them; a single
#              sequencing error in an abundant clone then lands EXACTLY on a different
#              library member, and arrives labelled ref_exact. No structural test can
#              reject that read, because the sequence really is in the library. The
#              abundance ratio can: a real clone is not reliably a hundredth of its
#              1-base neighbour in every sample it appears in.
#
# This is the one place where dropping the read-count cutoff cost something real, so the
# scope is a parameter rather than a silent choice, and INS-009 Part D picks it on
# training simulations.
.find_satellites <- function(long, ratio = 0.01, max_d = "auto", scope = c("de_novo", "all"),
                             keys = NULL, L = NULL) {
  scope <- match.arg(scope)
  k <- long[!type %in% c("dropped", "not_in_reference"),
            list(count = sum(count)), by = c("barcode_id", "sample_name")]
  tot <- k[, list(tot = sum(count)), by = "barcode_id"][order(-tot)]
  dn <- if (identical(scope, "all"))
          unique(long[!type %in% c("dropped", "not_in_reference"), barcode_id])
        else unique(long[type == "de_novo", barcode_id])
  if (!any(tot$barcode_id %in% dn)) return(NULL)
  # INS-029: rows are compared on their L-bp windows, one read end at a time. Before 0.6.1
  # the ids themselves were compared and ids of different lengths were skipped, so a 44 bp
  # de novo copy was never tested against its 60 bp reference parent (INS-028).
  if (is.null(keys)) {
    ids <- tot$barcode_id
    keys <- data.table::data.table(barcode_id = ids, cls = "all", win = ids)
  }
  keys <- keys[barcode_id %in% tot$barcode_id]
  if (is.null(L)) L <- nchar(keys$win[1])
  if (any(nchar(keys$win) != L))
    stop("Internal error: the satellite test was given sequences of different lengths.", call. = FALSE)
  dmax <- if (identical(max_d, "auto")) floor(L / 6) else as.integer(max_d)
  keys[, tot := tot$tot[match(barcode_id, tot$barcode_id)]]
  res <- list()
  for (e in unique(keys$cls)) {
    kp <- keys[cls == e][order(-tot)]
    kc <- kp[barcode_id %in% dn]
    if (!nrow(kc)) next
    asc <- rev(kp$tot)
    n_scan <- nrow(kp) - findInterval(kc$tot / ratio, asc, left.open = TRUE)
    kc <- kc[n_scan > 0]; n_scan <- n_scan[n_scan > 0]
    if (!nrow(kc)) next
    hit <- nearest_parent_cpp(kc$win, kp$win, as.integer(n_scan), as.integer(dmax))
    res[[e]] <- data.table::data.table(child = kc$barcode_id, parent = kp$barcode_id[hit$parent],
                                       distance = hit$distance)
  }
  if (!length(res)) return(NULL)
  cand <- data.table::rbindlist(res)
  cand <- cand[!is.na(parent) & distance <= dmax & parent != child]
  # a row seen at both read ends keeps its nearest parent
  cand <- cand[order(distance)][!duplicated(child)]
  if (!nrow(cand)) return(NULL)
  # every sample with the copy must hold the parent at >= 1 / ratio times its reads
  cc <- k[cand, on = c(barcode_id = "child"), list(child = barcode_id, parent = i.parent, sample_name, count)]
  cc[k, pcount := i.count, on = c(parent = "barcode_id", "sample_name")]
  cc[is.na(pcount), pcount := 0]
  ok <- cc[, list(ok = all(count <= ratio * pcount + 5)), by = "child"]
  cand <- cand[child %in% ok[ok == TRUE, child]]
  if (!nrow(cand)) return(NULL)
  # a parent that is itself a satellite: follow the chain to the top
  for (it in 1:5) {
    j <- match(cand$parent, cand$child)
    if (!any(!is.na(j))) break
    cand[!is.na(j), parent := cand$parent[j[!is.na(j)]]]
  }
  cand[, list(child, parent, distance)]
}

# For each query window, the single reference whose window is within `d`
# mismatches (Hamming). Candidates come from d + 1 blocks (pigeonhole: a match
# within d mismatches shares at least one block exactly). Queries with no or
# several such references (or whose window several references share) are left out.
.near_reference <- function(query, ref_win, ref, d = 2) {
  out <- data.table::data.table(query = character(), ref_name = character(), ref_seq = character())
  query <- unique(query[nchar(query) == nchar(ref_win[1])])
  if (!length(query)) return(out)
  L <- nchar(query[1]); nb <- d + 1
  cuts <- floor(seq(0, L, length.out = nb + 1))
  cand <- data.table::rbindlist(lapply(seq_len(nb), function(b) {
    s <- cuts[b] + 1; e <- cuts[b + 1]
    qk <- substr(query, s, e); rk <- substr(ref_win, s, e)
    hit <- which(rk %in% qk)
    if (!length(hit)) return(NULL)
    merge(data.table::data.table(query = query, key_b = qk),
          data.table::data.table(key_b = rk[hit], i = hit), by = "key_b", allow.cartesian = TRUE)[, list(query, i)]
  }))
  if (!nrow(cand)) return(out)
  cand <- unique(cand)
  ham <- function(a, b) vapply(seq_along(a), function(j) sum(utf8ToInt(a[j]) != utf8ToInt(b[j])), integer(1))
  cand[, dist := ham(query, ref_win[i])]
  cand <- cand[dist <= d & dist > 0]
  if (!nrow(cand)) return(out)
  best <- cand[, list(dmin = min(dist), n_best = sum(dist == min(dist)), i = i[which.min(dist)]), by = query]
  # windows shared by several references are ambiguous
  bw <- ref_win[best$i]
  ub <- unique(bw)
  n_same <- tabulate(match(ref_win[ref_win %in% ub], ub), length(ub))[match(bw, ub)]
  best <- best[n_best == 1 & n_same == 1]
  if (!nrow(best)) return(out)
  data.table::data.table(query = best$query, ref_name = ref$ref_name[best$i], ref_seq = ref$ref_seq[best$i])
}
