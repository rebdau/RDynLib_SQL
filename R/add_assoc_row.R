#' Add a new association to an association table
#'
#' @param Assoc Existing association data.frame.
#' @param new_row Single-row association data.frame.
#'
#' @return Updated association data.frame.
#' @noRd
add_assoc_row <- function(Assoc, new_row) {
  
  # Columns defining a unique association
  key_cols <- c(
    "ref_compound_accession",
    "ref_experiment_accession",
    "target_compound_accession",
    "target_experiment_accession"
  )
  
  # Validate new association
  if (nrow(new_row) != 1L) {
    stop("new_row must contain exactly one association.")
  }
  
  new_row <- load_assoc(new_row)$Assoc_df
  
  # Check whether association already exists
  is_existing <- rep(TRUE, nrow(Assoc))
  
  for (col in key_cols) {
    is_existing <- is_existing &
      Assoc[[col]] == new_row[[col]]
  }
  
  # Append only new associations
  if (!any(is_existing)) {
    Assoc <- rbind(Assoc, new_row)
  }
  
  return(Assoc)
}