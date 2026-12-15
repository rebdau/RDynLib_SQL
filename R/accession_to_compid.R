#' @title Retrieve compound IDs from compound accessions or original compound IDs
#'
#' @description
#' Retrieves the current compound identifiers associated with complete or
#' partial compound accessions or original compound identifiers stored in
#' a DynLib SQLite database.
#'
#' @details
#' The original compound identifier corresponds to the numeric component
#' following the last hyphen in the compound accession. This identifier
#' remains unchanged when compound IDs are shifted during database merging.
#'
#' Partial matching is supported for \code{compound_accession}, whereas
#' \code{old_compound_id} requires an exact match of the final component
#' of the accession.
#'
#' When both parameters are provided, both conditions must be satisfied.
#' Multiple values within each parameter are supported.
#'
#' @param sql_path Character string specifying the path to the SQLite
#'     database.
#' @param compound_accession Optional character vector containing complete
#'     or partial compound accession identifiers.
#' @param old_compound_id Optional numeric or character vector containing
#'     original compound identifiers corresponding to the last component
#'     of the compound accession.
#'
#' @return A data frame containing the current \code{compound_id} and
#'     the corresponding \code{compound_accession}.
#'
#' @import DBI
#' @import RSQLite
#'
#' @author Ahlam Mentag, Rebecca Dauwe
#'
#' @export
accession_to_compid <- function(
    sql_path,
    compound_accession = NULL,
    old_compound_id = NULL
) {
  
  # Validate input parameters
  if (is.null(compound_accession) && is.null(old_compound_id)) {
    stop(
      "Provide either 'compound_accession' or 'old_compound_id'.",
      call. = FALSE
    )
  }
  
  # Connect to the SQLite database
  con_qt <- DBI::dbConnect(
    RSQLite::SQLite(),
    sql_path,
    flags = RSQLite::SQLITE_RO
  )
  
  on.exit(DBI::dbDisconnect(con_qt), add = TRUE)
  
  conditions <- character()
  params <- list()
  
  # Partial matching of compound accessions
  if (!is.null(compound_accession)) {
    
    compound_accession <- unique(
      as.character(unlist(compound_accession))
    )
    
    if (!length(compound_accession) ||
        anyNA(compound_accession) ||
        any(!nzchar(trimws(compound_accession)))) {
      stop("Invalid compound accession.", call. = FALSE)
    }
    
    accession_conditions <- paste(
      rep(
        "compound_accession LIKE ?",
        length(compound_accession)
      ),
      collapse = " OR "
    )
    
    conditions <- c(
      conditions,
      paste0("(", accession_conditions, ")")
    )
    
    params <- c(
      params,
      as.list(paste0("%", compound_accession, "%"))
    )
  }
  
  # Exact matching of original compound identifiers
  if (!is.null(old_compound_id)) {
    
    old_compound_id <- unique(
      trimws(as.character(unlist(old_compound_id)))
    )
    
    if (!length(old_compound_id) ||
        anyNA(old_compound_id) ||
        any(!grepl("^[0-9]+$", old_compound_id))) {
      stop(
        "'old_compound_id' must contain only numeric identifiers.",
        call. = FALSE
      )
    }
    
    id_conditions <- paste(
      rep(
        "compound_accession LIKE ?",
        length(old_compound_id)
      ),
      collapse = " OR "
    )
    
    conditions <- c(
      conditions,
      paste0("(", id_conditions, ")")
    )
    
    params <- c(
      params,
      as.list(paste0("%-", old_compound_id))
    )
  }
  
  # Construct the SQL query
  query <- sprintf(
    "SELECT compound_id, compound_accession
         FROM ms_compound
         WHERE %s",
    paste(conditions, collapse = " AND ")
  )
  
  compounds <- DBI::dbGetQuery(
    con_qt,
    query,
    params = params
  )
  
  return(compounds)
}