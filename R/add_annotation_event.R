#' @title Import annotation events from a CSV file into a DynLib database
#'
#' @description
#' Imports semicolon-separated records into \code{annotation_history}.
#' The table is created if it does not exist.
#'
#' @details
#' The CSV must contain \code{compound_id} and \code{date}. The following
#' columns are optional: \code{expid}, \code{compound_accession},
#' \code{author}, \code{annotation_type}, \code{previous_name},
#' \code{new_name}, \code{previous_status}, \code{new_status},
#' \code{source_database}, \code{source_experiment_accession},
#' \code{source_compound_accession}, \code{description}, and
#' \code{references}. Optional columns absent from the CSV are stored
#' as SQL NULL.
#'
#' The aliases \code{type} and \code{reference} are accepted for
#' \code{annotation_type} and \code{references}, respectively. If both
#' names are present, the current column name takes precedence.
#'
#' The \code{ms_compound} table is used to check that each compound exists.
#' Rows with unknown compound IDs are skipped. All inserted field values
#' come from the CSV, except \code{annotation_id}, which is assigned
#' automatically by SQLite. Any \code{annotation_id} in the CSV is ignored.
#'
#' Each eligible CSV row is inserted as a separate event, including when
#' several annotations have the same compound ID and date. The schema
#' changes and the import are performed in one transaction.
#'
#' @param sql_path Character scalar. Path to the SQLite DynLib database.
#' @param csv_file Character scalar. Path to the semicolon-separated CSV file.
#'
#' @return Invisibly returns the number of annotation rows inserted.
#' @author Ahlam Mentag
#' @export
add_annotation_event <- function(sql_path, csv_file) {
  annot <- readr::read_csv2(
    csv_file,
    show_col_types = FALSE,
    trim_ws = TRUE,
    col_types = readr::cols(.default = readr::col_character())
  )
  
  aliases <- c(type = "annotation_type", reference = "references")
  for (old in names(aliases)) {
    current <- aliases[[old]]
    if (old %in% names(annot) && !current %in% names(annot)) {
      names(annot)[names(annot) == old] <- current
    }
  }
  
  required <- c("compound_id", "date")
  missing <- setdiff(required, names(annot))
  if (length(missing)) {
    stop("Missing CSV columns: ", paste(missing, collapse = ", "))
  }
  
  for (field in required) {
    values <- annot[[field]]
    if (any(is.na(values) | !nzchar(trimws(values)))) {
      stop(field, " must not contain missing or blank values.")
    }
  }
  if (any(!grepl("^[0-9]+$", annot$compound_id))) {
    stop("compound_id must contain valid integer identifiers.")
  }
  
  optional_types <- c(
    expid = "INTEGER",
    compound_accession = "TEXT",
    author = "TEXT",
    annotation_type = "TEXT",
    previous_name = "TEXT",
    new_name = "TEXT",
    previous_status = "TEXT",
    new_status = "TEXT",
    source_database = "TEXT",
    source_experiment_accession = "TEXT",
    source_compound_accession = "TEXT",
    description = "TEXT",
    references = "TEXT"
  )
  
  fields <- c(required, names(optional_types))
  for (field in setdiff(fields, names(annot))) {
    annot[[field]] <- rep(NA_character_, nrow(annot))
  }
  annot <- annot[, fields, drop = FALSE]
  
  con <- DBI::dbConnect(RSQLite::SQLite(), sql_path)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  inserted <- DBI::dbWithTransaction(con, {
    DBI::dbExecute(con, '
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
        "references" TEXT
      )
    ')
    
    history_fields <- DBI::dbListFields(con, "annotation_history")
    
    for (old in names(aliases)) {
      current <- aliases[[old]]
      if (old %in% history_fields && !current %in% history_fields) {
        DBI::dbExecute(
          con,
          paste(
            "ALTER TABLE annotation_history RENAME COLUMN",
            DBI::dbQuoteIdentifier(con, old),
            "TO",
            DBI::dbQuoteIdentifier(con, current)
          )
        )
      }
    }
    
    history_fields <- DBI::dbListFields(con, "annotation_history")
    for (field in setdiff(names(optional_types), history_fields)) {
      DBI::dbExecute(
        con,
        paste(
          "ALTER TABLE annotation_history ADD COLUMN",
          DBI::dbQuoteIdentifier(con, field),
          optional_types[[field]]
        )
      )
    }
    
    valid_ids <- DBI::dbGetQuery(
      con,
      "SELECT compound_id FROM ms_compound"
    )$compound_id
    
    annot <- annot[
      annot$compound_id %in% as.character(valid_ids),
      ,
      drop = FALSE
    ]
    
    if (nrow(annot) == 0L) {
      0L
    } else {
      sql <- paste0(
        "INSERT INTO annotation_history (",
        paste(DBI::dbQuoteIdentifier(con, fields), collapse = ", "),
        ") VALUES (",
        paste(rep("?", length(fields)), collapse = ", "),
        ")"
      )
      
      DBI::dbExecute(con, sql, params = unname(as.list(annot)))
    }
  })
  
  invisible(inserted)
}