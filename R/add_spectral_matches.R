#' @title adding names from a similarity table to the 'name' column in a sql 
#'         database.
#'         
#' @param con_recipient 'character(1)' connection to the sqlite database.
#' 
#' @param sim_table 'character(1)' path to the similarity table with the matches 
#'  of some compounds.
#'  
#'  @return fill the 'name' column in the ms_compounds table the names from 
#'  similar compounds.
#'  
#'  @import DBI
#'  @import dplyr
#'  @import tools
#'  
#'  @author Ahlam Mentag
#'  
#'  @export
add_spectral_matches <- function(
    con_recipient, sim_table, con_source, source_database = NULL
) {
  if (nrow(sim_table) == 0L) return(invisible(0L))
  
  if (is.null(source_database)) {
    databases <- DBI::dbGetQuery(con_source, "PRAGMA database_list")
    source_file <- databases$file[databases$name == "main"]
    if (length(source_file) != 1L || is.na(source_file) || !nzchar(source_file)) {
      stop("Supply source_database for a reference database without a filename.")
    }
    source_database <- tools::file_path_sans_ext(basename(source_file))
  }
  
  if (!is.character(source_database) || length(source_database) != 1L ||
      is.na(source_database) || !nzchar(trimws(source_database))) {
    stop("source_database must identify the reference database.")
  }
  source_database <- trimws(source_database)
  
  fields <- c(
    match_name = "target_name",
    match_compound_id = "target_compound_id",
    match_spectrum_id = "target_spectrum_id",
    match_precursor_mz = "target_precursorMz",
    match_score = "score",
    match_common = "matched_peaks_count",
    match_mslevel = "target_msLevel",
    match_spectrum_type = "target_spectrum_type"
  )
  keys <- c("query_spectrum_id", "query_compound_id")
  required <- c(keys, unname(fields))
  missing <- setdiff(required, names(sim_table))
  if (length(missing)) {
    stop("Missing match columns: ", paste(missing, collapse = ", "))
  }
  
  matches <- unique(as.data.frame(sim_table)[, required, drop = FALSE])
  if (anyNA(matches[, c(keys, "target_spectrum_id", "target_compound_id")])) {
    stop("Query and target spectrum and compound IDs are required.")
  }
  if (anyDuplicated(matches$query_spectrum_id)) {
    stop("Several different matches were supplied for the same query spectrum.")
  }
  
  reference <- DBI::dbGetQuery(con_source, "
    SELECT s.spectrum_id, c.compound_id, c.compound_accession,
           e.experiment_accession
    FROM msms_spectrum AS s
    JOIN ms_compound AS c ON c.compound_id = s.compound_id
    LEFT JOIN experiment AS e ON e.expid = c.expid
  ")
  if (anyDuplicated(reference$spectrum_id)) {
    stop("The source database returned duplicate spectrum IDs.")
  }
  
  index <- match(as.character(matches$target_spectrum_id),
                 as.character(reference$spectrum_id))
  linked_compounds <- as.character(reference$compound_id[index])
  valid <- !is.na(index) &
    linked_compounds == as.character(matches$target_compound_id)
  if (!all(valid %in% TRUE)) {
    stop("Some target spectrum and compound IDs do not agree with con_source.")
  }
  
  values <- matches[, unname(fields), drop = FALSE]
  names(values) <- names(fields)
  values$match_compound_accession <- trimws(reference$compound_accession[index])
  values$match_source_database <- source_database
  values$match_source_experiment_accession <-
    trimws(reference$experiment_accession[index])
  
  missing_accession <- function(x) {
    is.na(x) | toupper(x) %in% c("", "NULL", "NA", "N/A")
  }
  if (any(missing_accession(values$match_compound_accession) |
          missing_accession(values$match_source_experiment_accession))) {
    stop("Some matched reference compounds or experiments lack an accession.")
  }
  
  column_types <- c(
    match_name = "TEXT", match_compound_id = "INTEGER",
    match_spectrum_id = "INTEGER", match_precursor_mz = "REAL",
    match_score = "REAL", match_common = "INTEGER", match_mslevel = "INTEGER",
    match_spectrum_type = "TEXT", match_compound_accession = "TEXT",
    match_source_database = "TEXT", match_source_experiment_accession = "TEXT"
  )
  
  updated <- DBI::dbWithTransaction(con_recipient, {
    existing <- DBI::dbListFields(con_recipient, "msms_spectrum")
    for (col in setdiff(names(column_types), existing)) {
      DBI::dbExecute(
        con_recipient,
        sprintf("ALTER TABLE msms_spectrum ADD COLUMN %s %s",
                col, column_types[[col]])
      )
    }
    
    assignments <- paste(paste0(names(values), " = ?"), collapse = ", ")
    params <- c(unname(as.list(values)), unname(as.list(matches[, keys])))
    n <- DBI::dbExecute(
      con_recipient,
      paste("UPDATE msms_spectrum SET", assignments,
            "WHERE spectrum_id = ? AND compound_id = ?"),
      params = params
    )
    if (n != nrow(matches)) {
      stop(n, " of ", nrow(matches), " spectra were found in the query database.")
    }
    n
  })
  
  invisible(updated)
}