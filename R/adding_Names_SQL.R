#' @title Add provisional compound names from spectral matches
#'
#' @description
#' Assigns provisional names to compounds in \code{ms_compound} using
#' spectral matches stored in \code{msms_spectrum}. The assigned name has
#' the form \code{!match_common!match_score!match_name}.
#'
#' @details
#' Matches are filtered by query spectrum type, MS level, and compound
#' identifier. A match must have a usable compound name, a match score,
#' and a matched peak count. For each eligible compound, the function
#' selects the match with the highest \code{match_score}. Ties are resolved
#' by the highest \code{match_common} (number of matched peaks), followed
#' by the lowest query \code{spectrum_id}.
#'
#' By default, only compounds with \code{annotation_status = "missing"}
#' are eligible. With \code{overwrite = TRUE}, compounds with provisional
#' annotations are also eligible. Curated annotations are always excluded.
#' For a provisional compound, the function skips the selected match if
#' the generated name is already assigned, or if a spectral matching
#' history row already records the same recipient compound, reference
#' compound accession, and generated name. If the selected match is
#' skipped, the function does not use a lower-ranked match.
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
#' The function creates \code{annotation_history} if it is absent, including
#' when no eligible matches are found.
#'
#' @param con_merged Open writable DBI connection to a SQLite DynLib database.
#' @param spectrum_type Single query spectrum type to consider.
#' @param msLevel Query MS level. Defaults to \code{2}. Use \code{NULL}
#'   to consider all MS levels.
#' @param compound_id Optional vector of compound identifiers. Use
#'   \code{NULL} to consider all compounds.
#' @param overwrite Logical value indicating whether existing provisional
#'   names can be replaced. Defaults to \code{FALSE}.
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
    overwrite = FALSE
) {
  if (missing(spectrum_type) || !is.character(spectrum_type) ||
      length(spectrum_type) != 1L || is.na(spectrum_type) ||
      !nzchar(trimws(spectrum_type))) {
    stop("spectrum_type must be a single non-empty character value.")
  }
  
  if (!is.null(msLevel) && (length(msLevel) != 1L || is.na(msLevel))) {
    stop("msLevel must be a single MS level or NULL.")
  }
  
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("overwrite must be TRUE or FALSE.")
  }
  
  required_tables <- c("ms_compound", "msms_spectrum")
  missing_tables <- setdiff(required_tables, DBI::dbListTables(con_merged))
  if (length(missing_tables)) {
    stop("Missing tables: ", paste(missing_tables, collapse = ", "))
  }
  
  if (!"annotation_status" %in% DBI::dbListFields(con_merged, "ms_compound")) {
    stop("ms_compound.annotation_status is missing.")
  }
  
  record_names <- function() {
    DBI::dbExecute(con_merged, '
      CREATE TABLE IF NOT EXISTS annotation_history (
        annotation_id INTEGER PRIMARY KEY AUTOINCREMENT, expid INTEGER,
        compound_id TEXT NOT NULL REFERENCES ms_compound(compound_id),
        compound_accession TEXT, date TEXT NOT NULL, author TEXT,
        annotation_type TEXT, previous_name TEXT, new_name TEXT,
        previous_status TEXT, new_status TEXT, source_database TEXT,
        source_experiment_accession TEXT, source_compound_accession TEXT,
        description TEXT, "references" TEXT
      )
    ')
    
    history_fields <- c(
      "expid", "compound_id", "compound_accession", "date", "author",
      "annotation_type", "previous_name", "new_name", "previous_status",
      "new_status", "source_database", "source_experiment_accession",
      "source_compound_accession", "description", "references"
    )
    missing_fields <- setdiff(
      history_fields, DBI::dbListFields(con_merged, "annotation_history")
    )
    if (length(missing_fields)) {
      stop(
        "Missing annotation_history columns: ",
        paste(missing_fields, collapse = ", ")
      )
    }
    
    candidates <- DBI::dbGetQuery(con_merged, "
      SELECT c.compound_id, c.compound_accession, c.expid,
             c.name AS previous_name, c.annotation_status,
             s.spectrum_id, s.ms_level, s.spectrum_type,
             s.match_name, s.match_score, s.match_common,
             s.match_mslevel, s.match_spectrum_type, s.match_spectrum_id,
             ref.compound_accession AS source_compound_accession,
             ref.expid AS source_expid
      FROM ms_compound AS c
      INNER JOIN msms_spectrum AS s ON c.compound_id = s.compound_id
      LEFT JOIN ms_compound AS ref ON s.match_compound_id = ref.compound_id
      WHERE s.match_name IS NOT NULL
        AND s.match_common IS NOT NULL
        AND s.match_score IS NOT NULL
      ORDER BY c.compound_id, s.match_score DESC,
               s.match_common DESC, s.spectrum_id
    ")
    
    if (!nrow(candidates)) return(0L)
    
    available_types <- unique(stats::na.omit(candidates$spectrum_type))
    if (!spectrum_type %in% available_types) {
      stop(
        "Unknown spectrum_type '", spectrum_type, "'. Available types: ",
        paste(available_types, collapse = ", ")
      )
    }
    
    match_name <- trimws(candidates$match_name, whitespace = "[\\h\\v]")
    eligible_status <- if (overwrite) c("missing", "provisional") else "missing"
    
    keep <- candidates$spectrum_type %in% spectrum_type &
      candidates$annotation_status %in% eligible_status &
      !is.na(match_name) &
      !toupper(match_name) %in% c("", "NULL", "NA", "N/A")
    
    if (!is.null(msLevel)) {
      keep <- keep & candidates$ms_level %in% msLevel
    }
    if (!is.null(compound_id)) {
      keep <- keep & candidates$compound_id %in% compound_id
    }
    
    candidates$match_name <- match_name
    candidates <- candidates[keep, , drop = FALSE]
    candidates <- candidates[!duplicated(candidates$compound_id), , drop = FALSE]
    if (!nrow(candidates)) return(0L)
    
    # Resolve provenance for reference compounds found in this database.
    local_source <- NA_character_
    if (DBI::dbExistsTable(con_merged, "metadata") &&
        all(c("name", "value") %in% DBI::dbListFields(con_merged, "metadata"))) {
      sources <- DBI::dbGetQuery(con_merged, "
        SELECT value FROM metadata WHERE lower(trim(name)) = 'source'
      ")$value
      sources <- unique(trimws(as.character(sources)))
      sources <- sources[
        !is.na(sources) & !toupper(sources) %in% c("", "NULL", "NA", "N/A")
      ]
      if (length(sources) == 1L) local_source <- sources[[1L]]
    }
    
    experiments <- NULL
    if (DBI::dbExistsTable(con_merged, "experiment") &&
        all(c("expid", "experiment_accession") %in%
            DBI::dbListFields(con_merged, "experiment"))) {
      experiments <- DBI::dbGetQuery(con_merged, "
        SELECT expid, experiment_accession FROM experiment
      ")
    }
    
    annotation_date <- format(Sys.Date(), "%d/%m/%Y")
    count <- 0L
    
    for (i in seq_len(nrow(candidates))) {
      row <- candidates[i, , drop = FALSE]
      new_name <- paste0(
        "!", row$match_common, "!", row$match_score, "!", row$match_name
      )
      
      if (row$annotation_status == "provisional") {
        if (isTRUE(row$previous_name == new_name)) next
        
        # Check the proposed name and reference accession for this recipient.
        if (!is.na(row$source_compound_accession)) {
          duplicate <- DBI::dbGetQuery(con_merged, "
            SELECT 1
            FROM annotation_history
            WHERE compound_id = ?
              AND source_compound_accession = ?
              AND new_name = ?
              AND annotation_type = 'spectral matching'
            LIMIT 1
          ", params = list(
            row$compound_id, row$source_compound_accession, new_name
          ))
          if (nrow(duplicate)) next
        }
      }
      
      source_database <- NA_character_
      source_experiment_accession <- NA_character_
      if (!is.na(row$source_expid)) {
        source_database <- local_source
        if (!is.null(experiments)) {
          j <- match(row$source_expid, experiments$expid)
          if (!is.na(j)) {
            source_experiment_accession <- experiments$experiment_accession[j]
          }
        }
      }
      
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
        auto_unbox = TRUE, na = "null", digits = NA
      ))
      
      updated <- DBI::dbExecute(con_merged, "
        UPDATE ms_compound
        SET name = ?, annotation_status = 'provisional'
        WHERE compound_id = ?
          AND annotation_status = ?
          AND name IS ?
      ", params = list(
        new_name, row$compound_id, row$annotation_status, row$previous_name
      ))
      
      if (updated != 1L) {
        stop("Could not update compound ", row$compound_id, ".")
      }
      
      DBI::dbExecute(con_merged, '
        INSERT INTO annotation_history (
          expid, compound_id, compound_accession, date, author,
          annotation_type, previous_name, new_name, previous_status, new_status,
          source_database, source_experiment_accession,
          source_compound_accession, description, "references"
        ) VALUES (
          ?, ?, ?, ?, NULL,
          \'spectral matching\', ?, ?, ?, \'provisional\',
          ?, ?, ?, ?, NULL
        )
      ', params = list(
        row$expid, row$compound_id, row$compound_accession, annotation_date,
        row$previous_name, new_name, row$annotation_status,
        source_database, source_experiment_accession,
        row$source_compound_accession, description
      ))
      
      count <- count + 1L
    }
    
    count
  }
  
  updated_count <- DBI::dbWithTransaction(con_merged, record_names())
  message(updated_count, " compound name update(s) recorded in annotation_history.")
  invisible(updated_count)
}
