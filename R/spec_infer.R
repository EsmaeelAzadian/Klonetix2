# Read-structure profiling, spec inference and spec checking (all deterministic) -------
#
# These functions summarise the first reads of a sample and judge a spec on them.
# They are deterministic: the same checks apply to a spec written by hand or
# inferred by infer_barcode_spec().

# first sample of a folder, first n reads of R1 / R2

# constant regions: frequent k-mers assembled greedily into contigs

# per-position IUPAC class from distinct sequences (not reads, so a few large
# clones do not make a random position look constant)

# per-position composition of read segments, aligned left (downstream of a
# constant region) or right (upstream of it); coverage is over reads, the
# IUPAC class and entropy over distinct segments

# counting never runs on an unaccepted draft
.require_accepted <- function(spec) {
  st <- spec$provenance$status
  if (!is.null(st) && identical(st, "draft"))
    stop("Spec '", spec$name, "' is a draft. Use a built-in spec such as \"SPLINTR\".",
         call. = FALSE)
  invisible(TRUE)
}
