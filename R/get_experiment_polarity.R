#' Retrieve experiment polarity
#'
#' @noRd
get_experiment_polarity <- function(con, expnr) {
  
  experiment <- DBI::dbGetQuery(
    con,
    "SELECT mode FROM experiment WHERE expid = ?",
    params = list(as.character(expnr))
  )
  
  if (nrow(experiment) != 1L) {
    stop("Experiment ", expnr, " could not be uniquely identified.")
  }
  
  mode <- tolower(trimws(experiment$mode))
  
  if (is.na(mode) || !mode %in% c("neg", "pos")) {
    stop("Invalid ionization mode for experiment ", expnr, ".")
  }
  
  return(if (mode == "neg") 0L else 1L)
}