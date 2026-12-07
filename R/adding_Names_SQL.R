#' @title Add provisional compound names from spectral matches
#'
#' @description
#' Assigns provisional names in \code{ms_compound} from spectral matches
#' stored in \code{msms_spectrum}. The assigned name has the form
#' \code{!match_common!match_score!match_name}.
#'
#' @details
#' Selects one eligible match per compound, prioritizing the highest score,
#' then the highest number of matched peaks, then the lowest query spectrum ID.
#' Each successful update adds a row to \code{annotation_history}, including
#' when the same compound was annotated earlier that day. The assigned name
#' is stored in \code{description} and its provenance in \code{annotation_events}.
#' The database must already contain the \code{annotation_status} column
#' and the history table must contain \code{annotation_events}.
#'
#' @param con_merged A \code{DBIConnection} to the SQLite DynLib database.
#' @param spectrum_type Query spectrum type.
#' @param msLevel Query MS level. Defaults to \code{2}. Use \code{NULL}
#'   to consider all MS levels.
#' @param compound_id Optional vector of compound identifiers. Use \code{NULL}
#'   to consider all compounds.
#' @param overwrite If \code{FALSE} (default), only compounds with missing
#'   annotations are eligible. If \code{TRUE}, existing names can be replaced.
#'   
#' @return Invisibly returns the number of compounds whose names were updated.
#' 
#' @author Ahlam Mentag, Rebecca Dauwe
#' 
#' @export
adding_Names_SQL <- function(
    con_merged,
    spectrum_type,
    msLevel = 2,
    compound_id = NULL,
    overwrite = FALSE
) {
  required_tables <- c("ms_compound", "msms_spectrum", "annotation_history")
  missing_tables <- setdiff(required_tables, DBI::dbListTables(con_merged))
  if (length(missing_tables)) {
    stop("Missing table(s): ", paste(missing_tables, collapse = ", "))
  }
  
  if (missing(spectrum_type) || !is.character(spectrum_type) ||
      length(spectrum_type) != 1L || is.na(spectrum_type) ||
      !nzchar(trimws(spectrum_type))) {
    stop("`spectrum_type` must be a single non-empty character value.")
  }
  
  if (!is.null(msLevel) && (length(msLevel) != 1L || is.na(msLevel))) {
    stop("`msLevel` must be a single MS level or NULL.")
  }
  
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("`overwrite` must be TRUE or FALSE.")
  }
  
  if (!"annotation_status" %in% DBI::dbListFields(con_merged, "ms_compound")) {
    stop("ms_compound.annotation_status is missing. Run add_annotation_status_SQL() first.")
  }
  
  if (!"annotation_events" %in% DBI::dbListFields(con_merged, "annotation_history")) {
    stop("annotation_history.annotation_events is missing from this database.")
  }
  
  candidates <- DBI::dbGetQuery(
    con_merged,
    "
    SELECT c.compound_id, c.expid, c.annotation_status,
           s.ms_level, s.spectrum_type, s.match_name, s.match_score,
           s.match_common, s.match_mslevel, s.match_spectrum_type,
           s.match_spectrum_id,
           ref.compound_accession AS match_compound_accession
    FROM ms_compound AS c
    INNER JOIN msms_spectrum AS s ON c.compound_id = s.compound_id
    LEFT JOIN ms_compound AS ref ON s.match_compound_id = ref.compound_id
    WHERE s.match_name IS NOT NULL
      AND s.match_common IS NOT NULL
      AND s.match_score IS NOT NULL
    ORDER BY c.compound_id, s.match_score DESC, s.match_common DESC, s.spectrum_id
    "
  )
  
  if (!nrow(candidates)) {
    message("No matches available.")
    return(invisible(0L))
  }
  
  available_types <- unique(stats::na.omit(candidates$spectrum_type))
  if (!spectrum_type %in% available_types) {
    stop(
      "`spectrum_type` '", spectrum_type,
      "' was not found. Available spectrum types: ",
      paste(available_types, collapse = ", ")
    )
  }
  
  match_name <- trimws(candidates$match_name, whitespace = "[\\h\\v]")
  keep <- candidates$spectrum_type %in% spectrum_type &
    !is.na(match_name) &
    !toupper(match_name) %in% c("", "NULL", "NA", "N/A")
  
  if (!is.null(msLevel)) {
    keep <- keep & candidates$ms_level %in% msLevel
  }
  if (!is.null(compound_id)) {
    keep <- keep & candidates$compound_id %in% compound_id
  }
  if (!overwrite) {
    keep <- keep & candidates$annotation_status %in% "missing"
  }
  
  candidates <- candidates[keep, , drop = FALSE]
  candidates <- candidates[!duplicated(candidates$compound_id), , drop = FALSE]
  
  if (!nrow(candidates)) {
    message("No eligible compound names to update for the selected filters.")
    return(invisible(0L))
  }
  
  candidates$new_name <- paste0(
    "!", candidates$match_common, "!", candidates$match_score,
    "!", candidates$match_name
  )
  candidates$annotation_type <- ifelse(
    candidates$annotation_status == "missing", "name addition", "name update"
  )
  candidates$annotation_events <- paste0(
    "ms_level=", candidates$ms_level,
    "; spectrum_type=", candidates$spectrum_type,
    "; match_mslevel=", candidates$match_mslevel,
    "; match_spectrum_type=", candidates$match_spectrum_type,
    "; match_compound_accession=", candidates$match_compound_accession,
    "; match_spectrum_id=", candidates$match_spectrum_id
  )
  annotation_date <- format(Sys.Date(), "%d/%m/%Y")
  
  updated_count <- DBI::dbWithTransaction(con_merged, {
    .ensure_annotation_history(con_merged)
    count <- 0L
    
    for (i in seq_len(nrow(candidates))) {
      updated <- DBI::dbExecute(
        con_merged,
        "
        UPDATE ms_compound
        SET name = ?, annotation_status = 'provisional'
        WHERE compound_id = ? AND annotation_status = ?
        ",
        params = list(
          candidates$new_name[i],
          candidates$compound_id[i],
          candidates$annotation_status[i]
        )
      )
      
      if (updated == 0L) next
      
      DBI::dbExecute(
        con_merged,
        "
        INSERT INTO annotation_history
          (expid, compound_id, date, type, description, annotation_events)
        VALUES (?, ?, ?, ?, ?, ?)
        ",
        params = list(
          candidates$expid[i],
          candidates$compound_id[i],
          annotation_date,
          candidates$annotation_type[i],
          candidates$new_name[i],
          candidates$annotation_events[i]
        )
      )
      
      count <- count + 1L
    }
    
    count
  })
  
  message(
    updated_count,
    " compound name update(s) processed and recorded in annotation_history."
  )
  invisible(updated_count)
}