skip_if_no_starcode <- function() {
  if (is.na(find_starcode())) skip("Starcode not available")
}
