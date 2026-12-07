add_annotation_status_SQL <- function(sql_path) {
  con <- DBI::dbConnect(
    RSQLite::SQLite(),
    dbname = sql_path,
    flags = RSQLite::SQLITE_RW
  )
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  if (!DBI::dbExistsTable(con, "ms_compound")) {
    stop("The database does not contain an ms_compound table.")
  }
  
  added <- DBI::dbWithTransaction(con, {
    if ("annotation_status" %in% DBI::dbListFields(con, "ms_compound")) {
      FALSE
    } else {
      DBI::dbExecute(con, "
        ALTER TABLE ms_compound
        ADD COLUMN annotation_status TEXT NOT NULL DEFAULT 'missing'
        CHECK (annotation_status IN ('missing', 'provisional', 'curated'))
      ")
      
      compounds <- DBI::dbGetQuery(con, "
        SELECT compound_id, name FROM ms_compound
      ")
      
      # Replace invalid bytes in the working copy used for classification.
      name <- iconv(compounds$name, from = "UTF-8", to = "UTF-8", sub = "byte")
      name <- trimws(name, whitespace = "[\\h\\v]")
      has_name <- !is.na(name) &
        !toupper(name) %in% c("", "NULL", "NA", "N/A")
      
      if (any(has_name)) {
        DBI::dbExecute(
          con,
          "UPDATE ms_compound SET annotation_status = ? WHERE compound_id = ?",
          params = list(
            ifelse(startsWith(name[has_name], "!"), "provisional", "curated"),
            compounds$compound_id[has_name]
          )
        )
      }
      
      TRUE
    }
  })
  
  invisible(added)
}