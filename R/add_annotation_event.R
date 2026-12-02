#' @title Add annotations from a CSV file to a DynLib database
#'
#' @description
#' Imports semicolon-separated annotation records into
#' \code{annotation_history}, creating the table if necessary. The file must
#' contain \code{expid}, \code{compound_id}, \code{date}, \code{type},
#' \code{description}, and \code{references}. The singular column name
#' \code{reference} is also accepted.
#'
#' @details
#' A record with the same compound ID and date updates the existing row.
#' Existing transfer events stored in \code{annotation_events} are preserved.
#' Rows whose compound IDs are absent from \code{ms_compound} are skipped.
#'
#' @param sql_path Path to the SQLite DynLib database.
#' @param csv_file Path to the semicolon-separated annotation file.
#' @return Invisibly returns the number of CSV rows processed.
#' @author Ahlam Mentag
#' @export
add_annotation_event <- function(sql_path, csv_file) {
  con <- DBI::dbConnect(RSQLite::SQLite(), sql_path)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  annot <- readr::read_csv2(
    csv_file, show_col_types = FALSE, trim_ws = TRUE,
    col_types = readr::cols(.default = readr::col_character())
  )
  annot <- annot[, !grepl("^\\.\\.\\.[0-9]+$", names(annot)), drop = FALSE]
  if ("reference" %in% names(annot) && !"references" %in% names(annot)) {
    names(annot)[names(annot) == "reference"] <- "references"
  }
  
  required <- c("expid", "compound_id", "date", "type", "description", "references")
  missing <- setdiff(required, names(annot))
  if (length(missing)) {
    stop("Missing columns: ", paste(missing, collapse = ", "),
         "\nColumns found:\n", paste(names(annot), collapse = ", "))
  }
  if (any(is.na(annot$compound_id) | trimws(annot$compound_id) == "" |
          is.na(annot$date) | trimws(annot$date) == "")) {
    stop("compound_id and date must not contain missing values.")
  }
  if (any(!grepl("^[0-9]+$", annot$compound_id))) {
    stop("compound_id must contain valid integer identifiers.")
  }
  
  invisible(DBI::dbWithTransaction(con, {
    .ensure_annotation_history(con)
    valid_ids <- DBI::dbGetQuery(con, "SELECT compound_id FROM ms_compound")$compound_id
    annot <- annot[annot$compound_id %in% as.character(valid_ids), , drop = FALSE]
    sql <- '
      INSERT INTO annotation_history (expid, compound_id, date, type, description, "references")
      VALUES (?, ?, ?, ?, ?, ?)
      ON CONFLICT(compound_id, date) DO UPDATE SET
        expid = excluded.expid,
        type = excluded.type,
        description = excluded.description,
        "references" = excluded."references"
    '
    for (i in seq_len(nrow(annot))) {
      DBI::dbExecute(con, sql, params = unname(as.list(annot[i, required])))
    }
    nrow(annot)
  }))
}
