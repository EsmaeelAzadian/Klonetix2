# column names used inside data.table / ggplot2 expressions
utils::globalVariables(c(
  # INS-009: data.table NSE columns from contamination.R and the B2 support record.
  "bio",
  "evidence",
  "flagged_barcodes",
  "flagged_reads",
  "led_reads",
  "led_run",
  "ratio",
  "sample_reads",
  "share_of_reads",
  "source_reads",
  "src_population",
  "src_reads",
  "src_sample",
  "support_flags",
  "support_umis",
"i", "f", "m", "child", "parent", "pcount", "i.parent", "i.count", "distance", "tot", "main", "file_index", "sample_name", "barcode", "count", "rank", "freq", "n_same", "key_b", "dist", "dmin", "n_best", "query", 
  ".", "a", "b", "assignment", "barcode_id", "barcode_sequence", "centroid", "cls",
  "count", "denovo_seq", "end", "file_index", "FP", "i.centroid", "i.ref_name",
  "i.ref_seq", "i.seq", "len", "members", "n", "n_cols", "Proportion", "reads",
  "ref_name", "ref_seq", "sample_name", "Sample", "size", "total_reads", "TotalReads",
  "twin_group", "type", "UMAP1", "UMAP2", "w", "win", "Barcode", "fill", "text",
  "value", "group", "status", "percent", "class", "true", "observed",
  "time", "plot_freq", "barcode", "label", "xv", "y", "cv", "lower", "upper", "subject", "share",
  "tissue", "specificity", "dominant_tissue", "mean_freq", "p_value", "v", "read_share", "set",
  "peak_freq", "ratio_to_top", "top_freq", "flag", "n_subjects", "direction", "fdr", "series",
  "x", "y", "pct", "colour_key", "freq", "id", "Barcode", "a", "b", "only_mm"))

# single-cell
utils::globalVariables(c(
  ".BY", "accuracy", "barcodes", "bc", "cell", "cell_barcode", "cell_id", "cells", "clone", "clone_id",
  "established", "expected", "expected_doublets", "g", "grp", "gumi", "hl", "i.expected_doublets",
  "i.jaccard", "i.n_clone", "i.p_doublet", "jaccard", "kept", "key", "kx_clone", "kx_score",
  "log2_enrichment", "mean_score", "mid", "mx", "n_barcodes", "n_bc", "n_cells", "n_clone", "nb",
  "ncomb", "no_cell_barcode", "p_doublet", "samples", "top", "u", "umi", "umis", "umis_corrected"))

# ledger
utils::globalVariables(c("foreign_only","foreign_read_share","in_ledger","larger_elsewhere","led_peak","n_a","n_b","n_eff","n_other","N_other","n_own","N_pair","n_reference","n_sample","n_samples","ord","other_population","other_rank","own_peak","population","population_other","populations","q_value","reads_sample","reads_total","run","runs","se_peak","shared","shared_larger_elsewhere","shared_reads","top_hits"))

# INS-005: columns used inside data.table expressions by clone_distribution(),
# its deprecated wrappers, and clone_fate_bias()
utils::globalVariables(c("present", "present_in_baseline", "baseline_freq", "level",
                         "rho", "s", "unit_used", "n_level_only", "n_from_baseline",
                         "frac_clones_from_baseline", "frac_reads_from_baseline",
                         "n_levels", "n_clones", "by"))
utils::globalVariables(c("X", "Y", "PC1", "PC2", "largest_in"))
# 0.7.15: data.table columns named by R CMD check as undefined globals
utils::globalVariables(c("amb_win", "cen_amb", "Clone", "in_reference", "looks_like_error_copy",
                         "name", "ratio_total", "what", "d", "j", "r", "p3", "p5"))
