.ensure_annotation_status_SQL <- function(con) {
  if ("annotation_status" %in% DBI::dbListFields(con, "ms_compound")) {
    return(invisible(NULL))
  }
  
  DBI::dbWithTransaction(con, {
    if (!"annotation_status" %in% DBI::dbListFields(con, "ms_compound")) {
      DBI::dbExecute(con, "
        ALTER TABLE ms_compound
        ADD COLUMN annotation_status TEXT NOT NULL DEFAULT 'missing'
        CHECK (annotation_status IN ('missing', 'provisional', 'curated'))
      ")
      
      compounds <- DBI::dbGetQuery(con, "
        SELECT compound_id, name FROM ms_compound
      ")
      
      name <- trimws(compounds$name, whitespace = "[\\h\\v]")
      missing_name <- is.na(name) |
        toupper(name) %in% c("", "NULL", "NA", "N/A")
      
      named <- !missing_name
      if (any(named)) {
        DBI::dbExecute(
          con,
          "UPDATE ms_compound SET annotation_status = ? WHERE compound_id = ?",
          params = list(
            ifelse(startsWith(name[named], "!"), "provisional", "curated"),
            compounds$compound_id[named]
          )
        )
      }
    }
  })
  
  invisible(NULL)
}