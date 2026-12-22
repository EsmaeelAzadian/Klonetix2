# Clone sets: AND / OR / NOT logic over samples, animals and abundance -------------
#
# A clone set is defined by a logical expression that is evaluated once per
# clone. Inside the expression:
#
#   * sample-level predicates take a condition on colData, e.g.
#       present(tissue == "lung")             detected in any lung sample
#       present(day >= 14, all = TRUE)        detected in every sample from day 14
#       n_present(tissue == "blood") >= 2     detected in at least 2 blood samples
#       freq(tissue == "lung") > 0.01         max frequency in lung above 1%
#       change(day == 7, day == 21) > 1       log2 change from day 7 to day 21 above 1
#       share(tissue == "lung", tissue %in% c("lung", "liver")) > 0.8
#   * a quantifier repeats an expression within each animal and counts them:
#       in_subjects(present(tissue == "lung") & !present(tissue == "liver"), at_least = 3)
#   * earlier sets are referenced with in_set("name");
#   * rowData columns are available by name (e.g. in_reference, assignment);
#   * & | ! xor() combine everything.
#
# Predicates on a selection with no samples return NA ("cannot tell"), and NA
# propagates through & | ! with R's three-valued logic. A clone whose final
# value is NA is not in the set; their number is reported as `undetermined`.

# evaluate a gate expression for every clone; with `by`, evaluate within each
# group (e.g. mouse) and require it in at_least / a fraction of the groups

#' Members of a clone set
#' @param se SummarizedExperiment.
#' @param name Set name.
#' @param labels Return legend labels (`bc_abr`) instead of sequences, if present.
#' @return Character vector.
#' @noRd
get_clone_set <- function(se, name, labels = FALSE) {
  col <- paste0("set_", name)
  rd <- SummarizedExperiment::rowData(se)
  if (!col %in% names(rd)) stop("No clone set '", name, "'.")
  keep <- rd[[col]] %in% TRUE
  if (labels && "bc_abr" %in% names(rd)) rd$bc_abr[keep] else rownames(se)[keep]
}

# resolve a set name to its members (for plotting arguments)
.resolve_clones <- function(se, x) {
  if (is.character(x) && length(x) == 1 && paste0("set_", x) %in% names(SummarizedExperiment::rowData(se)))
    return(get_clone_set(se, x))
  x
}
