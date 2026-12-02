#' @title Add provisional compound names from spectral matches
#'
#' @description
#' Assigns compound names in \code{ms_compound} using spectral similarity
#' matches stored in \code{msms_spectrum}. Each assigned name has the form
#' \code{!match_common!match_score!match_name}, and its
#' \code{annotation_status} is set to \code{"provisional"}.
#'
#' @details
#' The function selects one eligible match per compound. It prioritizes the
#' highest \code{match_score}, then the highest \code{match_common}, and
#' finally the lowest query spectrum identifier. Matches with missing or
#' placeholder names are excluded.
#'
#' If \code{ms_compound.annotation_status} is absent, the function creates
#' and initializes it from the existing names. SQL \code{NULL}, blank or
#' whitespace-only names, and the placeholders \code{"NULL"}, \code{"NA"},
#' and \code{"N/A"} are classified as \code{"missing"}. Names beginning
#' with \code{!} after trimming are classified as \code{"provisional"}.
#' Other names are classified as \code{"curated"}. Subsequent calls use
#' the stored status to determine eligibility.
#'
#' When a name is written, the function records the change in
#' \code{annotation_history} as a name addition or update. The history
#' entry includes the query and matched spectrum types and MS levels,
#' the matched spectrum identifier, and the matched compound accession
#' when available. The function creates the history table and adds the
#' \code{annotation_events} column as needed. A second update to the same
#' compound on the same date updates that day's history row.
#'
#' @param con_merged A \code{DBIConnection} to the SQLite DynLib database.
#' @param spectrum_type \code{character(1)}. Spectrum type of the query
#'   spectra whose stored matches are considered for name assignment.
#' @param msLevel \code{integer(1)} or \code{NULL}. MS level of the query
#'   spectra. The default is \code{2}, corresponding to MS2 spectra.
#'   Use \code{NULL} to consider all MS levels.
#' @param compound_id Integer vector or \code{NULL}. Compound identifiers
#'   eligible for name assignment. The default, \code{NULL}, considers
#'   all compounds.
#' @param overwrite \code{logical(1)}. If \code{FALSE} (default), only
#'   compounds with annotation status \code{"missing"} are eligible.
#'   If \code{TRUE}, existing provisional or curated names can also be
#'   replaced. The replacement is saved with status \code{"provisional"}.
#'
#' @return Invisibly returns the number of compounds whose names were
#'   added or updated, or zero if no compounds were updated.
#'
#' @author Ahlam Mentag, Rebecca Dauwe
#' @export
adding_Names_SQL <- function(
    con_merged,
    spectrum_type,
    msLevel = 2,
    compound_id = NULL,
    overwrite = FALSE
) {
  required_tables <- c("ms_compound", "msms_spectrum")
  missing_tables <- setdiff(required_tables, DBI::dbListTables(con_merged))
  
  if (length(missing_tables) > 0L) {
    stop("Missing table(s): ", paste(missing_tables, collapse = ", "))
  }
  
  if (missing(spectrum_type) ||
      !is.character(spectrum_type) ||
      length(spectrum_type) != 1L ||
      is.na(spectrum_type) ||
      !nzchar(trimws(spectrum_type))) {
    stop("`spectrum_type` must be a single non-empty character value.")
  }
  
  if (!is.null(msLevel) && (length(msLevel) != 1L || is.na(msLevel))) {
    stop("`msLevel` must be a single MS level or NULL.")
  }
  
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("`overwrite` must be TRUE or FALSE.")
  }
  
  .ensure_annotation_status_SQL(con_merged)
  
  # Order candidates so the first eligible match is the best for each compound.
  candidates <- DBI::dbGetQuery(
    con_merged,
    "
    SELECT
      c.compound_id,
      c.expid,
      c.annotation_status,
      s.ms_level,
      s.spectrum_type,
      s.match_name,
      s.match_score,
      s.match_common,
      s.match_mslevel,
      s.match_spectrum_type,
      s.match_spectrum_id,
      ref.compound_accession AS match_compound_accession
    FROM ms_compound AS c
    INNER JOIN msms_spectrum AS s
      ON c.compound_id = s.compound_id
    LEFT JOIN ms_compound AS ref
      ON s.match_compound_id = ref.compound_id
    WHERE s.match_name IS NOT NULL
      AND s.match_common IS NOT NULL
      AND s.match_score IS NOT NULL
    ORDER BY c.compound_id,
             s.match_score DESC,
             s.match_common DESC,
             s.spectrum_id
    "
  )
  
  if (nrow(candidates) == 0L) {
    message("No matches available.")
    return(invisible(0L))
  }
  
  available_types <- unique(candidates$spectrum_type)
  available_types <- available_types[!is.na(available_types)]
  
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
  candidates <- candidates[
    !duplicated(candidates$compound_id), , drop = FALSE
  ]
  
  if (nrow(candidates) == 0L) {
    message("No eligible compound names to update for the selected filters.")
    return(invisible(0L))
  }
  
  candidates$new_name <- paste0(
    "!", candidates$match_common,
    "!", candidates$match_score,
    "!", candidates$match_name
  )
  
  candidates$annotation_type <- ifelse(
    candidates$annotation_status == "missing",
    "name addition",
    "name update"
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
    DBI::dbExecute(
      con_merged,
      '
      CREATE TABLE IF NOT EXISTS annotation_history (
        annotation_id INTEGER PRIMARY KEY AUTOINCREMENT,
        expid INTEGER,
        compound_id INTEGER NOT NULL,
        date TEXT NOT NULL,
        type TEXT,
        description TEXT,
        "references" TEXT,
        annotation_events TEXT,
        FOREIGN KEY(compound_id) REFERENCES ms_compound(compound_id),
        UNIQUE(compound_id, date)
      )
      '
    )
    
    history_fields <- DBI::dbListFields(con_merged, "annotation_history")
    
    if (!"references" %in% history_fields) {
      if ("reference" %in% history_fields) {
        DBI::dbExecute(
          con_merged,
          'ALTER TABLE annotation_history RENAME COLUMN "reference" TO "references"'
        )
      } else {
        DBI::dbExecute(
          con_merged,
          'ALTER TABLE annotation_history ADD COLUMN "references" TEXT'
        )
      }
    }
    
    if (!"annotation_events" %in% history_fields) {
      DBI::dbExecute(
        con_merged,
        "ALTER TABLE annotation_history ADD COLUMN annotation_events TEXT"
      )
    }
    
    duplicates <- DBI::dbGetQuery(
      con_merged,
      "
      SELECT compound_id, date
      FROM annotation_history
      GROUP BY compound_id, date
      HAVING COUNT(*) > 1
      LIMIT 1
      "
    )
    
    if (nrow(duplicates) > 0L) {
      stop("Duplicate (compound_id, date) pairs exist in annotation_history.")
    }
    
    DBI::dbExecute(
      con_merged,
      "
      CREATE UNIQUE INDEX IF NOT EXISTS idx_annotation_compound_date
      ON annotation_history(compound_id, date)
      "
    )
    
    count <- 0L
    
    for (i in seq_len(nrow(candidates))) {
      # Skip the write if the status changed after candidate selection.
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
      
      if (updated == 0L) {
        next
      }
      
      DBI::dbExecute(
        con_merged,
        "
        INSERT INTO annotation_history (
          expid, compound_id, date, type, description, annotation_events
        )
        VALUES (?, ?, ?, ?, ?, ?)
        ON CONFLICT(compound_id, date)
        DO UPDATE SET
          expid = excluded.expid,
          type = excluded.type,
          description = excluded.description,
          annotation_events = excluded.annotation_events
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