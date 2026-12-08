#' Initialize an empty association table
#'
#' @return An empty data.frame with the standard association columns.
#' @noRd
#' @author Ahlam Mentag, Rebecca Dauwe
#' 
init_assoc <- function() {
  data.frame(
    ref_compound_accession = character(0),
    ref_experiment_accession = character(0),
    ref_instrument = character(0),
    ref_mode = character(0),
    target_compound_accession = character(0),
    target_experiment_accession = character(0),
    target_instrument = character(0),
    target_mode = character(0),
    stringsAsFactors = FALSE
  )
}