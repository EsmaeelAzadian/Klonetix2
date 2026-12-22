# Simulated SPLINTR reads for the tests (moved here from R/simulate.R).
simulate_splintr_experiment <- function(outdir,
                                        samples = NULL,
                                        n_reference = 20000, n_clones = 400, n_denovo = 15,
                                        n_prefix_twins = 150, n_mch = 5, mch_frac = 0.003,
                                        reads_per_library = 20000, cells_per_sample = 20000,
                                        r1_length = 100, r2_length = 100,
                                        seq_error = 0.002, pcr_error_frac = 0.06, short_frac = 0.02,
                                        gzip = TRUE, seed = 1,
                                        spec = "SPLINTR", library = NULL, contaminant_library = NULL) {
  .keep_user_seed()
  set.seed(seed)
  spec <- read_barcode_spec(spec)
  L <- as.integer(spec$barcode$length); Lmin <- as.integer(spec$barcode$min_length)
  pats <- spec$barcode$libraries
  if (is.null(library)) library <- names(pats)[1]
  if (is.null(contaminant_library)) contaminant_library <- if ("mCh" %in% names(pats) && library != "mCh") "mCh" else NA
  if (is.na(contaminant_library)) { n_mch <- 0; mch_frac <- 0 }
  main_pat <- pats[[library]]
  if (is.null(samples)) {
    samples <- data.frame(
      sample = c("Sim_FL1_Day3", "Sim_FL1_Day10", "Sim_FL1_Day14", "Sim_FL1_Day31",
                 "Sim_FL2_Day10", "Sim_FL2_Day31", "Sim_FL3_Day3"),
      flask = c("FL1", "FL1", "FL1", "FL1", "FL2", "FL2", "FL3"),
      day = c(3, 10, 14, 31, 10, 31, 3),
      n_pcr = c(2, 2, 2, 2, 2, 2, 1), stringsAsFactors = FALSE)
  }
  fq_dir <- file.path(outdir, "fastq")
  dir.create(fq_dir, recursive = TRUE, showWarnings = FALSE)

  # ---- reference library -----------------------------------------------------
  ref <- unique(.rand_pattern(n_reference, main_pat))
  # prefix twins: same first Lmin bp, different rest
  if (Lmin >= L) n_prefix_twins <- 0
  tw_i <- sample(length(ref), n_prefix_twins)
  tw <- paste0(substr(ref[tw_i], 1, Lmin), substr(.rand_pattern(n_prefix_twins, main_pat), Lmin + 1, L))
  ref <- unique(c(ref, tw))
  ref_names <- paste0("SIM_", library, "_Barcode_", seq_along(ref))
  tw_pairs <- data.frame(a = ref[tw_i], b = tw, stringsAsFactors = FALSE)

  # ---- clones --------------------------------------------------------------------
  # include twins: 30 pairs with only member `a` in the experiment, 10 pairs with both
  n_one <- min(30, nrow(tw_pairs)); n_both <- min(10, nrow(tw_pairs) - n_one)
  forced <- c(tw_pairs$a[seq_len(n_one)], unlist(tw_pairs[n_one + seq_len(n_both), c("a", "b")]))
  pool <- setdiff(ref, c(tw_pairs$a, tw_pairs$b))
  clones_ref <- unique(c(forced, sample(pool, n_clones - length(forced))))
  denovo <- setdiff(.rand_pattern(n_denovo, main_pat), ref)
  mch <- if (n_mch > 0) .rand_pattern(n_mch, pats[[contaminant_library]]) else character()
  clone_seq <- c(clones_ref, denovo)
  nc <- length(clone_seq)
  clones <- data.frame(sequence = clone_seq,
                       ref_name = ref_names[match(clone_seq, ref)],
                       type = ifelse(clone_seq %in% ref, "reference", "de_novo"),
                       p0 = stats::rlnorm(nc, 0, 1.2),
                       fitness = stats::rnorm(nc, 0, 0.04), stringsAsFactors = FALSE)
  win <- sample(nc, 6); clones$fitness[win] <- stats::runif(6, 0.12, 0.2)
  # de novo clones should be recoverable: give them ordinary-to-high abundance
  clones$p0[clones$type == "de_novo"] <- stats::rlnorm(sum(clones$type == "de_novo"), 1, 0.5)
  clones$p0 <- clones$p0 / sum(clones$p0)

  # PCR error copies: 3 per clone, one substitution each
  err_var <- lapply(clone_seq, function(s) vapply(1:3, function(k) .mutate1(s, main_pat), ""))

  flasks <- unique(samples$flask)
  flask_fit <- lapply(flasks, function(f) clones$fitness + stats::rnorm(nc, 0, 0.02)); names(flask_fit) <- flasks

  # ---- libraries -------------------------------------------------------------------
  truth <- list(); sheet <- list(); s_idx <- 0
  for (i in seq_len(nrow(samples))) {
    sm <- samples[i, ]
    p <- clones$p0 * exp(flask_fit[[sm$flask]] * sm$day) * stats::rlnorm(nc, 0, 0.15)
    p <- p / sum(p)
    cells <- as.vector(stats::rmultinom(1, cells_per_sample, p))   # shared bottleneck
    for (k in seq_len(sm$n_pcr)) {
      s_idx <- s_idx + 1
      lib <- paste0(sm$sample, "_PCR", k)
      nreads <- round(reads_per_library * stats::runif(1, 0.6, 1.4))
      w <- cells * stats::rgamma(nc, shape = 1 / 0.3^2, rate = 1 / 0.3^2)  # PCR noise
      n_m <- stats::rbinom(1, nreads, mch_frac)
      rc <- as.vector(stats::rmultinom(1, nreads - n_m, w))
      clone_of_read <- rep(seq_len(nc), rc)
      seqs <- clone_seq[clone_of_read]
      has_err <- stats::runif(length(seqs)) < pcr_error_frac
      if (any(has_err)) {
        v <- sample(1:3, sum(has_err), replace = TRUE)
        seqs[has_err] <- mapply(function(ci, vi) err_var[[ci]][vi], clone_of_read[has_err], v)
      }
      seqs <- c(seqs, sample(mch, n_m, replace = TRUE))
      seqs <- seqs[sample.int(length(seqs))]
      tag <- sprintf("_S%d_L001", s_idx)
      .write_pair(seqs, file.path(fq_dir, paste0(lib, tag)), r1_length, r2_length,
                  seq_error, short_frac, gzip, spec)
      truth[[lib]] <- data.frame(library = lib, sequence = clone_seq, true_reads = rc, cells = cells,
                                 true_prop = p, stringsAsFactors = FALSE)
      sheet[[lib]] <- data.frame(sample_name = lib, sample = sm$sample, replicate = paste0("PCR", k),
                                 flask = sm$flask, day = sm$day, stringsAsFactors = FALSE)
    }
  }
  ref_path <- file.path(outdir, paste0("reference_", library, ".fasta"))
  writeLines(paste0(">", ref_names, "\n", ref), ref_path)
  clones_path <- file.path(outdir, "truth_clones.csv")
  utils::write.csv(clones, clones_path, row.names = FALSE)
  tc_path <- file.path(outdir, "truth_counts.csv")
  utils::write.csv(do.call(rbind, truth), tc_path, row.names = FALSE)
  ss_path <- file.path(outdir, "sample_sheet.csv")
  utils::write.csv(do.call(rbind, sheet), ss_path, row.names = FALSE)
  utils::write.csv(data.frame(a = tw_pairs$a, b = tw_pairs$b,
                              a_in_experiment = tw_pairs$a %in% clone_seq, b_in_experiment = tw_pairs$b %in% clone_seq),
                   file.path(outdir, "truth_prefix_twins.csv"), row.names = FALSE)
  message("Simulated ", s_idx, " libraries (", nc, " clones, ", length(ref), " reference barcodes) in ", outdir)
  invisible(list(fastq_dir = fq_dir, reference = ref_path, truth_clones = clones_path,
                 truth_counts = tc_path, sample_sheet = ss_path))
}

.IUPAC_BASES <- list(A = "A", C = "C", G = "G", T = "T", N = c("A", "C", "G", "T"),
                     R = c("A", "G"), Y = c("C", "T"), S = c("C", "G"), W = c("A", "T"),
                     K = c("G", "T"), M = c("A", "C"), B = c("C", "G", "T"), D = c("A", "G", "T"),
                     H = c("A", "C", "T"), V = c("A", "C", "G"))

.rand_pattern <- function(n, pattern) {
  pat <- strsplit(pattern, "")[[1]]
  cols <- lapply(pat, function(t) { b <- .IUPAC_BASES[[t]]; if (length(b) == 1) rep(b, n) else sample(b, n, TRUE) })
  do.call(paste0, cols)
}

# one substitution that keeps the library pattern (errors that break the
# pattern are filtered by the structure check anyway; this mimics the
# surviving copies)
.mutate1 <- function(s, pattern) {
  pat <- strsplit(pattern, "")[[1]]
  ok <- which(lengths(.IUPAC_BASES[pat]) > 1)
  pos <- ok[sample.int(length(ok), 1)]
  b <- substr(s, pos, pos)
  alt <- setdiff(.IUPAC_BASES[[pat[pos]]], b)
  substr(s, pos, pos) <- sample(alt, 1)
  s
}


.add_errors <- function(x, rate) {
  n <- length(x); len <- nchar(x)
  q <- strrep("I", len)
  ne <- stats::rbinom(n, len, rate)
  if (sum(ne) == 0) return(list(seq = x, qual = q))
  ri <- rep(seq_len(n), ne)
  pos <- vapply(ri, function(i) sample.int(len[i], 1), 1L)
  rank <- stats::ave(ri, ri, FUN = seq_along)
  for (k in unique(rank)) {
    j <- rank == k
    r <- ri[j]; p <- pos[j]
    old <- substr(x[r], p, p)
    new <- vapply(old, function(b) sample(setdiff(c("A", "C", "G", "T"), b), 1), "")
    substr(x[r], p, p) <- new
    low <- stats::runif(length(r)) < 0.8
    qq <- q[r]; substr(qq[low], p[low], p[low]) <- "#"; q[r] <- qq
  }
  list(seq = x, qual = q)
}

.write_pair <- function(bc, prefix, r1_length, r2_length, seq_error, short_frac, gzip, spec) {
  n <- length(bc); L <- as.integer(spec$barcode$length); Lmin <- as.integer(spec$barcode$min_length)
  down1 <- "TGCTAATGCGTACTGACTAGAGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCTCGTATGCCGTCTTCTGCTTGAAAAAAAAAAAAAAAAAAAA"
  down2 <- "TAGTCAATCGTACATGGTCAGAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTAAAAAAAAAAAAAAAAAAAA"
  stag <- c("", "A", "CT", "GCA", "TGCA", "ACGTA", "CGTACG", "GTACGTA", "TACGTACG")
  u <- unique(bc); rc <- .revcomp(u)[match(bc, u)]
  make <- function(rn, down, len) {
    x <- spec$reads[[rn]]
    if (nzchar(x$anchor)) {   # random stagger before the anchor, then any gap
      st <- sample(stag, n, TRUE)
      lead <- paste0(st, x$anchor, .rand_pattern(1, strrep("N", x$start)))
    } else {                  # fixed position: random bases up to `start`
      lead <- if (x$start > 0) .rand_pattern(n, strrep("N", x$start)) else rep("", n)
    }
    body <- if (identical(x$orientation, "reverse")) rc else bc
    list(seq = substr(paste0(lead, body, x$after, down), 1, len), lead = nchar(lead))
  }
  has1 <- !is.null(spec$reads$R1); has2 <- !is.null(spec$reads$R2)
  if (has1) { a1 <- make("R1", down1, r1_length); r1 <- a1$seq }
  else { r1 <- .rand_pattern(n, strrep("N", max(1L, r1_length))); a1 <- list(lead = rep(0L, n)) }
  if (has2) { a2 <- make("R2", down2, r2_length); r2 <- a2$seq }
  # short reads: R1 and R2 trimmed so each covers only part of the barcode
  sh <- which(stats::runif(n) < short_frac)
  if (length(sh)) {
    lo <- min(Lmin + 1L, L); hi <- max(lo, L - max(1L, round(L / 12)))
    k1 <- a1$lead[sh] + sample(lo:hi, length(sh), TRUE)
    if (has1) r1[sh] <- substr(r1[sh], 1, k1)
    if (has2) {
      k2 <- a2$lead[sh] + sample(max(1L, round(L / 12)):max(1L, round(L / 4)), length(sh), TRUE)
      r2[sh] <- substr(r2[sh], 1, k2)
    }
  }
  ext <- if (gzip) ".fastq.gz" else ".fastq"
  w <- function(path, s, q) {
    con <- if (gzip) gzfile(path, "w") else file(path, "w")
    on.exit(close(con))
    writeLines(paste0("@SIM:", seq_len(n), " ", basename(path), "\n", s, "\n+\n", q), con)
  }
  e1 <- .add_errors(r1, seq_error); w(paste0(prefix, "_R1_001", ext), e1$seq, e1$qual)
  if (has2) { e2 <- .add_errors(r2, seq_error); w(paste0(prefix, "_R2_001", ext), e2$seq, e2$qual) }
}

random_barcodes <- function(n, spec = "SPLINTR", library = NULL) {
  spec <- read_barcode_spec(spec)
  pats <- spec$barcode$libraries
  if (is.null(library)) library <- names(pats)[1]
  if (!library %in% names(pats)) stop("Library '", library, "' is not in the spec (", paste(names(pats), collapse = ", "), ").")
  out <- character()
  while (length(out) < n) out <- unique(c(out, .rand_pattern(ceiling((n - length(out)) * 1.05) + 10, pats[[library]])))
  out[seq_len(n)]
}

write_barcode_fastq <- function(barcodes, prefix, spec = "SPLINTR", r1_length = 100, r2_length = 100,
                                seq_error = 0.002, short_frac = 0.02, gzip = TRUE) {
  spec <- read_barcode_spec(spec)
  if (!length(barcodes)) stop("No reads to write.")
  dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
  .write_pair(barcodes, prefix, r1_length, r2_length, seq_error, short_frac, gzip, spec)
  ext <- if (gzip) ".fastq.gz" else ".fastq"
  invisible(paste0(prefix, c("_R1_001", "_R2_001"), ext))
}
