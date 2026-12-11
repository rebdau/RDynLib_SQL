#' Retrieve compounds and experiment metadata for alignment
#'
#' @param con A DBI connection to a DynLib SQLite database.
#' @param expnr Experiment identifier.
#'
#' @return A data.frame containing compound information and
#'         associated experiment metadata.
#' @noRd
load_alignment_compounds <- function(con, expnr) {
  
  # Check required accession columns
  if (!"compound_accession" %in%
      DBI::dbListFields(con, "ms_compound")) {
    stop("Missing compound_accession column in ms_compound.")
  }
  
  if (!"experiment_accession" %in%
      DBI::dbListFields(con, "experiment")) {
    stop("Missing experiment_accession column in experiment.")
  }
  
  # Retrieve compounds and experiment metadata
  compounds <- DBI::dbGetQuery(
    con,
    "
    SELECT
      c.retention_time,
      c.mass_measured,
      c.compound_id,
      c.expid,
      c.compound_accession,
      e.experiment_accession,
      e.machine AS instrument,
      e.mode
    FROM ms_compound c
    JOIN experiment e ON c.expid = e.expid
    WHERE c.expid = ?
    ",
    params = list(as.character(expnr))
  )
  
  # Validate accession numbers
  for (col in c("compound_accession", "experiment_accession")) {
    
    if (any(is.na(compounds[[col]]) |
            trimws(compounds[[col]]) == "")) {
      
      stop(
        "Missing ", col,
        " in experiment ", expnr, "."
      )
    }
  }
  
  # Check uniqueness of compound accessions
  if (anyDuplicated(compounds$compound_accession)) {
    stop(
      "Duplicated compound accessions in experiment ",
      expnr, "."
    )
  }
  
  return(compounds)
}