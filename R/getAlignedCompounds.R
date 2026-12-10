#' Retrieve aligned compounds
#'
#' @description
#' Retrieves compounds directly associated with one or several
#' compounds from a DynLib SQLite database using an accession-based
#' association table.
#'
#' @details
#' Persistent compound accessions are automatically retrieved from
#' the query database using the supplied compound IDs.
#'
#' Both the reference and target sides of the association table
#' are searched, independently of the direction in which the
#' original alignment was performed.
#'
#' Associated compound accessions are resolved into current local
#' compound IDs by searching the query database and, if provided,
#' additional target databases.
#'
#' If an associated compound cannot be found in the supplied
#' databases, its association is retained in the output, but its
#' local compound ID and database are set to NA.
#'
#' If an associated compound is present in several supplied
#' databases, one row is returned for each database.
#'
#' Only direct associations are retrieved. Indirect associations
#' through intermediate compounds are not considered.
#'
#' @param compound_id Vector containing one or several compound IDs
#'   from the query database.
#' @param db_path Character(1). Path to the DynLib SQLite database
#'   containing the query compounds.
#' @param Assoc An association data frame or the path to an
#'   existing tab-delimited association file.
#' @param target_db_path Character vector or NULL. Path(s) to
#'   additional DynLib SQLite databases in which associated
#'   compounds should be searched. If NULL, only the query
#'   database is searched. Default is NULL.
#'
#' @return A data frame containing the following columns:
#' \describe{
#'   \item{query_compound_id}{Current local ID of the query compound.}
#'   \item{compound_id}{Current local ID of the associated compound.}
#'   \item{query_compound_accession}{Query compound accession.}
#'   \item{compound_accession}{Associated compound accession.}
#'   \item{experiment_accession}{Associated experiment accession.}
#'   \item{instrument}{Instrument of the associated compound.}
#'   \item{mode}{Ionization mode of the associated compound.}
#'   \item{database}{Filename of the database containing the
#'     associated compound.}
#'   \item{query_experiment_accession}{Query experiment accession.}
#'   \item{query_instrument}{Instrument of the query compound.}
#'   \item{query_mode}{Ionization mode of the query compound.}
#'   \item{query_database}{Filename of the query database.}
#' }
#' Duplicate results are removed. If no associations are found,
#' an empty data frame with the same columns is returned.
#'
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#' @export
getAlignedCompounds <- function(
    compound_id,
    db_path,
    Assoc,
    target_db_path = NULL
) {
  
  # Validate query compound IDs
  compound_id <- unique(as.character(compound_id))
  
  if (length(compound_id) == 0L ||
      anyNA(compound_id) ||
      any(trimws(compound_id) == "")) {
    
    stop("Provide one or several valid compound IDs.")
  }
  
  # Validate query database path
  if (!is.character(db_path) ||
      length(db_path) != 1L ||
      is.na(db_path) ||
      !file.exists(db_path) ||
      dir.exists(db_path)) {
    
    stop("Query database file not found or invalid database path.")
  }
  
  # Validate additional target database paths
  if (!is.null(target_db_path)) {
    
    if (!is.character(target_db_path) ||
        anyNA(target_db_path) ||
        any(trimws(target_db_path) == "")) {
      
      stop("Provide valid target database paths.")
    }
    
    invalid_paths <- target_db_path[
      !file.exists(target_db_path) |
        dir.exists(target_db_path)
    ]
    
    if (length(invalid_paths) > 0L) {
      
      stop(
        "Target database file(s) not found: ",
        paste(invalid_paths, collapse = ", ")
      )
    }
  }
  
  # Validate association file
  if (is.character(Assoc) &&
      length(Assoc) == 1L &&
      !is.na(Assoc) &&
      !file.exists(Assoc)) {
    
    stop("Association file not found: ", Assoc)
  }
  
  if (is.null(Assoc)) {
    stop("Provide an association data frame or file path.")
  }
  
  # Load and validate association table
  assoc <- load_assoc(Assoc)$Assoc_df
  
  # Initialize empty output
  empty_result <- data.frame(
    query_compound_id = character(0),
    compound_id = character(0),
    query_compound_accession = character(0),
    compound_accession = character(0),
    query_experiment_accession = character(0),
    experiment_accession = character(0),
    query_instrument = character(0),
    instrument = character(0),
    query_mode = character(0),
    mode = character(0),
    query_database = character(0),
    database = character(0),
    stringsAsFactors = FALSE
  )
  
  # Internal function to retrieve compound IDs and accessions
  read_compounds <- function(path) {
    
    con <- DBI::dbConnect(
      RSQLite::SQLite(),
      path,
      flags = RSQLite::SQLITE_RO
    )
    
    on.exit(DBI::dbDisconnect(con), add = TRUE)
    
    required_cols <- c(
      "compound_id",
      "compound_accession"
    )
    
    if (!all(required_cols %in%
             DBI::dbListFields(con, "ms_compound"))) {
      
      stop(
        "Missing required columns in ms_compound: ",
        path
      )
    }
    
    compounds <- DBI::dbGetQuery(con, "
      SELECT compound_id, compound_accession
      FROM ms_compound
    ")
    
    compounds$compound_id <-
      as.character(compounds$compound_id)
    
    compounds$compound_accession <-
      as.character(compounds$compound_accession)
    
    return(compounds)
  }
  
  # Retrieve compounds from the query database
  query_db <- read_compounds(db_path)
  
  query <- query_db[
    query_db$compound_id %in% compound_id,
    ,
    drop = FALSE
  ]
  
  # Check that all query compounds were found
  missing_ids <- setdiff(
    compound_id,
    query$compound_id
  )
  
  if (length(missing_ids) > 0L) {
    
    stop(
      "Compound IDs not found in the query database: ",
      paste(missing_ids, collapse = ", ")
    )
  }
  
  # Check query accession validity
  if (anyNA(query$compound_accession) ||
      any(trimws(query$compound_accession) == "")) {
    
    stop("Missing compound accessions for query compounds.")
  }
  
  if (anyDuplicated(query$compound_id) ||
      anyDuplicated(query$compound_accession)) {
    
    stop("Query compounds could not be uniquely identified.")
  }
  
  # Search reference and target sides
  ref_keep <- assoc$ref_compound_accession %in%
    query$compound_accession
  
  target_keep <- assoc$target_compound_accession %in%
    query$compound_accession
  
  # Retrieve associated target compounds
  ref_matches <- data.frame(
    query_compound_accession =
      assoc$ref_compound_accession[ref_keep],
    compound_accession =
      assoc$target_compound_accession[ref_keep],
    query_experiment_accession =
      assoc$ref_experiment_accession[ref_keep],
    experiment_accession =
      assoc$target_experiment_accession[ref_keep],
    query_instrument =
      assoc$ref_instrument[ref_keep],
    instrument =
      assoc$target_instrument[ref_keep],
    query_mode =
      assoc$ref_mode[ref_keep],
    mode =
      assoc$target_mode[ref_keep],
    stringsAsFactors = FALSE
  )
  
  # Retrieve associated reference compounds
  target_matches <- data.frame(
    query_compound_accession =
      assoc$target_compound_accession[target_keep],
    compound_accession =
      assoc$ref_compound_accession[target_keep],
    query_experiment_accession =
      assoc$target_experiment_accession[target_keep],
    experiment_accession =
      assoc$ref_experiment_accession[target_keep],
    query_instrument =
      assoc$target_instrument[target_keep],
    instrument =
      assoc$ref_instrument[target_keep],
    query_mode =
      assoc$target_mode[target_keep],
    mode =
      assoc$ref_mode[target_keep],
    stringsAsFactors = FALSE
  )
  
  # Combine associations
  result <- unique(
    rbind(ref_matches, target_matches)
  )
  
  # Return empty result if no associations were found
  if (nrow(result) == 0L) {
    
    message(
      "No associations found for the supplied compound ID(s) ",
      "in the association table."
    )
    
    return(empty_result)
  }
  
  # Add current query compound IDs
  result$query_compound_id <- query$compound_id[
    match(
      result$query_compound_accession,
      query$compound_accession
    )
  ]
  
  result$query_database <- basename(db_path)
  
  # List databases in which associated compounds are searched
  db_paths <- unique(
    normalizePath(
      c(db_path, target_db_path),
      winslash = "/",
      mustWork = TRUE
    )
  )
  
  query_db_path <- normalizePath(
    db_path,
    winslash = "/",
    mustWork = TRUE
  )
  
  # Retrieve associated compound IDs from supplied databases
  lookup_list <- lapply(db_paths, function(path) {
    
    # Reuse query database data if already loaded
    if (path == query_db_path) {
      
      compounds <- query_db
      
    } else {
      
      compounds <- read_compounds(path)
    }
    
    # Retain associated compounds only
    compounds <- compounds[
      compounds$compound_accession %in%
        result$compound_accession,
      ,
      drop = FALSE
    ]
    
    # Check uniqueness within each database
    if (anyDuplicated(compounds$compound_accession)) {
      
      stop(
        "Duplicated associated compound accessions in database: ",
        path
      )
    }
    
    if (anyNA(compounds$compound_id) ||
        any(trimws(compounds$compound_id) == "")) {
      
      stop(
        "Missing compound IDs for associated compounds in: ",
        path
      )
    }
    
    compounds$database <- rep(
      basename(path),
      nrow(compounds)
    )
    
    return(compounds)
  })
  
  # Combine database lookup tables
  lookup <- do.call(rbind, lookup_list)
  
  # Count unresolved associated compounds
  associated_accessions <- unique(
    result$compound_accession
  )
  
  missing_accessions <- setdiff(
    associated_accessions,
    lookup$compound_accession
  )
  
  n_total <- length(associated_accessions)
  n_missing <- length(missing_accessions)
  
  # Warn if associated compounds cannot be resolved
  if (n_missing == n_total) {
    
    warning(
      "None of the associated compounds could be found ",
      "in the supplied databases. Please check whether the ",
      "correct target database(s) and/or association file ",
      "were specified.",
      call. = FALSE
    )
    
  } else if (n_missing > 0L) {
    
    warning(
      n_missing, " of ", n_total,
      " associated compounds could not be found ",
      "in the supplied databases. Please check whether the ",
      "correct target database(s) and/or association file ",
      "were specified.",
      call. = FALSE
    )
  }
  
  # Add current associated compound IDs and database names
  # Retain associations that could not be resolved
  result <- merge(
    result,
    lookup,
    by = "compound_accession",
    all.x = TRUE,
    sort = FALSE
  )
  
  # Reorder output columns
  result <- result[, names(empty_result), drop = FALSE]
  
  # Remove duplicate results
  result <- unique(result)
  
  rownames(result) <- NULL
  
  return(result)
}