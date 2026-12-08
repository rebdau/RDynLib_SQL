#' Construct an accession-based association row
#'
#' @param ref A single-row data.frame containing reference compound
#'        and experiment metadata.
#' @param target A single-row data.frame containing target compound
#'        and experiment metadata.
#'
#' @return A single-row association data.frame.
#' @noRd
create_assoc_row <- function(ref, target) {
  
  if (nrow(ref) != 1L || nrow(target) != 1L) {
    stop("Reference and target compounds must be uniquely identified.")
  }
  
  new_row <- data.frame(
    ref_compound_accession = ref$compound_accession,
    ref_experiment_accession = ref$experiment_accession,
    ref_instrument = ref$instrument,
    ref_mode = ref$mode,
    target_compound_accession = target$compound_accession,
    target_experiment_accession = target$experiment_accession,
    target_instrument = target$instrument,
    target_mode = target$mode,
    stringsAsFactors = FALSE
  )
  
  return(new_row)
}