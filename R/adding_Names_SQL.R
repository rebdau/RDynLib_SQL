#' @title Add provisional compound names from spectral matches
#'
#' @description
#' Assigns provisional names to compounds in \code{ms_compound} using
#' spectral matches stored in \code{msms_spectrum}. The assigned name has
#' the form \code{!match_common!match_score!match_name}.
#'
#' @details
#' Matches are filtered by query spectrum type, MS level, experiment
#' identifier, and compound identifier. A match must have a usable compound
#' name, a match score, and a matched peak count. For each eligible compound,
#' the function selects the match with the highest \code{match_score}.
#' Ties are resolved by the highest \code{match_common} (number of matched
#' peaks), followed by the lowest query \code{spectrum_id}.
#'
#' By default, only compounds with \code{annotation_status = "missing"}
#' are eligible. With \code{overwrite = TRUE}, compounds with provisional
#' annotations are also eligible. Curated annotations are always excluded.
#'
#' Duplicate annotations are detected by comparing normalized compound
#' names using \code{.transfer_label_key()}. Numerical annotation prefixes,
#' alignment-based provenance wrappers, surrounding square brackets,
#' structural confidence codes (ID, AN, KA, PU), and all information
#' following the confidence code are ignored during comparison.
#' Differences in capitalization and whitespace are also ignored.
#' Ion and substructure modifiers preceding the confidence code are
#' preserved.
#'
#' A selected match is skipped if its normalized name is already assigned
#' to the recipient compound or has previously been recorded in
#' \code{annotation_history} for that compound, regardless of annotation
#' type or reference provenance.
#'
#' If the selected match is skipped, the function does not use a
#' lower-ranked match.
#'
#' Name normalization is used only for comparison. The complete generated
#' annotation is preserved when writing to the database.
#'
#' Each successful update sets \code{annotation_status} to
#' \code{"provisional"} and inserts a row into \code{annotation_history}
#' with \code{annotation_type = "spectral matching"}. The row stores the
#' previous and new names and statuses, along with reference provenance
#' when available. Spectral match evidence is stored as JSON in
#' \code{description}. The \code{author} and \code{references} fields are
#' stored as SQL \code{NULL}. Compound updates and history inserts are
#' committed in the same transaction.
#'
#' The function creates \code{annotation_history} if it is absent,
#' including when no eligible matches are found.
#'
#' @param con_merged Open writable DBI connection to a SQLite DynLib database.
#' @param spectrum_type Character vector specifying one or more query
#'   spectrum types to consider. When multiple spectrum types are supplied,
#'   the best spectral match for each compound is selected across all
#'   specified spectrum types.
#' @param msLevel Query MS level. Defaults to \code{2}. Use \code{NULL}
#'   to consider all MS levels.
#' @param compound_id Optional vector of compound identifiers. Use
#'   \code{NULL} to consider all compounds.
#' @param overwrite Logical value indicating whether existing provisional
#'   names can be replaced. Defaults to \code{FALSE}.
#' @param expid Optional vector of experiment identifiers.
#'   Use \code{NULL} (default) to consider all experiments.
#'
#' @return Invisibly returns the number of compounds whose names were
#'   updated and recorded in \code{annotation_history}.
#' @author Ahlam Mentag, Rebecca Dauwe
#' @export
adding_Names_SQL <- function(
    con_merged,
    spectrum_type,
    msLevel = 2,
    compound_id = NULL,
    expid = NULL,
    overwrite = FALSE
) {
  
  if (missing(spectrum_type) || !is.character(spectrum_type) ||
      length(spectrum_type) == 0L || anyNA(spectrum_type) ||
      any(!nzchar(trimws(spectrum_type)))) {
    stop("spectrum_type must be a non-empty character vector.")
  }
  
  if (!is.null(msLevel) &&
      (length(msLevel) != 1L || is.na(msLevel))) {
    stop("msLevel must be a single MS level or NULL.")
  }
  
  if (!is.logical(overwrite) ||
      length(overwrite) != 1L || is.na(overwrite)) {
    stop("overwrite must be TRUE or FALSE.")
  }
  
  updated_count <- DBI::dbWithTransaction(con_merged, {
    
    # Ensure that annotation_history exists.
    DBI::dbExecute(con_merged, "
      CREATE TABLE IF NOT EXISTS annotation_history (
        annotation_id INTEGER PRIMARY KEY AUTOINCREMENT,
        expid INTEGER,
        compound_id TEXT NOT NULL REFERENCES ms_compound(compound_id),
        compound_accession TEXT,
        date TEXT NOT NULL,
        author TEXT,
        annotation_type TEXT,
        previous_name TEXT,
        new_name TEXT,
        previous_status TEXT,
        new_status TEXT,
        source_database TEXT,
        source_experiment_accession TEXT,
        source_compound_accession TEXT,
        description TEXT,
        \"references\" TEXT
      )
    ")
    
    provenance <- c(
      source_database = "match_source_database",
      source_experiment_accession = "match_source_experiment_accession",
      source_compound_accession = "match_compound_accession"
    )
    
    for (col in setdiff(
      names(provenance),
      DBI::dbListFields(con_merged, "annotation_history")
    )) {
      
      DBI::dbExecute(
        con_merged,
        sprintf(
          "ALTER TABLE annotation_history ADD COLUMN %s TEXT",
          col
        )
      )
    }
    
    spectrum_fields <- DBI::dbListFields(
      con_merged,
      "msms_spectrum"
    )
    
    source_columns <- ifelse(
      provenance %in% spectrum_fields,
      paste0("s.", provenance),
      "NULL"
    )
    
    source_select <- paste(
      source_columns,
      "AS",
      names(provenance),
      collapse = ", "
    )
    
    # Retrieve candidate spectral matches.
    candidates <- DBI::dbGetQuery(con_merged, paste0("
      SELECT c.compound_id, c.compound_accession, c.expid,
             c.name AS previous_name, c.annotation_status,
             s.spectrum_id, s.ms_level, s.spectrum_type,
             s.match_name, s.match_score, s.match_common,
             s.match_mslevel, s.match_spectrum_type,
             s.match_spectrum_id,
             ", source_select, "
      FROM ms_compound AS c
      JOIN msms_spectrum AS s
        ON c.compound_id = s.compound_id
      WHERE s.match_name IS NOT NULL
        AND s.match_common IS NOT NULL
        AND s.match_score IS NOT NULL
      ORDER BY c.compound_id,
               s.match_score DESC,
               s.match_common DESC,
               s.spectrum_id
    "))
    
    # Validate the requested spectrum types.
    available_types <- DBI::dbGetQuery(con_merged, "
      SELECT DISTINCT spectrum_type
      FROM msms_spectrum
    ")$spectrum_type
    
    unknown_types <- setdiff(
      spectrum_type,
      available_types
    )
    
    if (length(unknown_types) > 0L) {
      stop(
        "Unknown spectrum_type: ",
        paste(unknown_types, collapse = ", ")
      )
    }
    
    candidates$match_name <- trimws(
      candidates$match_name,
      whitespace = "[\\h\\v]"
    )
    
    eligible_status <- if (overwrite) {
      c("missing", "provisional")
    } else {
      "missing"
    }
    
    keep <- candidates$spectrum_type %in% spectrum_type &
      candidates$annotation_status %in% eligible_status &
      !is.na(candidates$match_name) &
      !toupper(candidates$match_name) %in%
      c("", "NULL", "NA", "N/A")
    
    if (!is.null(msLevel)) {
      keep <- keep & candidates$ms_level %in% msLevel
    }
    
    if (!is.null(compound_id)) {
      keep <- keep & candidates$compound_id %in% compound_id
    }
    
    if (!is.null(expid)) {
      keep <- keep & candidates$expid %in% expid
    }
    
    candidates <- candidates[keep, , drop = FALSE]
    
    # Retain the best spectral match for each compound.
    candidates <- candidates[
      !duplicated(candidates$compound_id),
      ,
      drop = FALSE
    ]
    
    annotation_date <- format(Sys.Date(), "%d/%m/%Y")
    count <- 0L
    
    for (i in seq_len(nrow(candidates))) {
      
      row <- candidates[i, , drop = FALSE]
      
      # Generate the complete spectral matching annotation.
      new_name <- paste0(
        "!",
        row$match_common,
        "!",
        row$match_score,
        "!",
        row$match_name
      )
      
      # Normalize the matched compound name for comparison only.
      annotation_key <- .transfer_label_key(row$match_name)
      
      # Skip unusable normalized names.
      if (.transfer_missing_value(annotation_key)) {
        next
      }
      
      # Check whether the same normalized name is already assigned
      # to the recipient compound.
      if (row$annotation_status == "provisional") {
        
        previous_key <- .transfer_label_key(
          row$previous_name
        )
        
        if (!is.na(previous_key) &&
            identical(previous_key, annotation_key)) {
          next
        }
      }
      
      # Retrieve all previously recorded annotations for the recipient.
      # Do not restrict the query by annotation type or source provenance.
      history <- DBI::dbGetQuery(con_merged, "
        SELECT new_name
        FROM annotation_history
        WHERE compound_id = ?
          AND new_name IS NOT NULL
      ", params = list(row$compound_id))
      
      # Normalize historical names using the same comparison rules.
      recorded_names <- unique(
        .transfer_label_key(history$new_name)
      )
      
      recorded_names <- recorded_names[
        !.transfer_missing_value(recorded_names)
      ]
      
      # Skip the selected match if the same compound name
      # has already been recorded in annotation_history.
      if (annotation_key %in% recorded_names) {
        next
      }
      
      # Retrieve source provenance.
      source_values <- unname(
        as.list(
          row[, names(provenance), drop = FALSE]
        )
      )
      
      # Store spectral matching evidence.
      description <- as.character(jsonlite::toJSON(
        list(
          query_spectrum_id = row$spectrum_id,
          query_ms_level = row$ms_level,
          query_spectrum_type = row$spectrum_type,
          match_spectrum_id = row$match_spectrum_id,
          match_ms_level = row$match_mslevel,
          match_spectrum_type = row$match_spectrum_type,
          match_name = row$match_name,
          match_score = row$match_score,
          match_common = row$match_common,
          match_compound_accession = row$source_compound_accession
        ),
        auto_unbox = TRUE,
        na = "null",
        digits = NA
      ))
      
      # Update the compound using the complete annotation.
      n <- DBI::dbExecute(con_merged, "
        UPDATE ms_compound
        SET name = ?,
            annotation_status = 'provisional'
        WHERE compound_id = ?
          AND annotation_status = ?
          AND name IS ?
      ", params = list(
        new_name,
        row$compound_id,
        row$annotation_status,
        row$previous_name
      ))
      
      if (n != 1L) {
        stop("Could not update compound ", row$compound_id, ".")
      }
      
      # Record the annotation and its original provenance.
      DBI::dbExecute(con_merged, "
        INSERT INTO annotation_history (
          expid,
          compound_id,
          compound_accession,
          date,
          author,
          annotation_type,
          previous_name,
          new_name,
          previous_status,
          new_status,
          source_database,
          source_experiment_accession,
          source_compound_accession,
          description,
          \"references\"
        ) VALUES (
          ?, ?, ?, ?, NULL,
          'spectral matching',
          ?, ?, ?, 'provisional',
          ?, ?, ?, ?, NULL
        )
      ", params = c(
        list(
          row$expid,
          row$compound_id,
          row$compound_accession,
          annotation_date,
          row$previous_name,
          new_name,
          row$annotation_status
        ),
        source_values,
        list(description)
      ))
      
      count <- count + 1L
    }
    
    count
  })
  
  message(
    updated_count,
    " compound name update(s) recorded in annotation_history."
  )
  
  invisible(updated_count)
}