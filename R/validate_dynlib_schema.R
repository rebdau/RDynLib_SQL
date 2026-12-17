#' Validate a DynLib SQLite database schema
#'
#' @description
#' Compares the schema of a DynLib SQLite database with a YAML specification
#' and reports any differences.
#'
#' @param db_file `character(1)` path to an existing DynLib SQLite database.
#' @param schema_file `character(1)` path to the YAML schema specification.
#'   Defaults to `"dynlib_ftms.yaml"` for ftms data or `"dynlib_qtof.yaml"` 
#'   for qtof data in the current working directory.
#'
#' @details
#' The database is opened in read-only mode. The function checks required
#' tables and columns, declared column types, `NOT NULL` declarations,
#' default SQL expressions, and primary, unique, and foreign key definitions
#' specified in the YAML file. These checks cover schema declarations only.
#'
#' @return A `data.frame` with one row per issue and the columns `database`,
#'   `table`, `column`, `issue`, `expected`, `observed`, and `repair_hint`.
#'   A data frame with zero rows indicates that all configured checks passed.
#'
#' @examples
#' \dontrun{
#' validate_dynlib_schema(
#'   db_file = "data/maize_qtofneg.sqlite",
#'   schema_file = "data/dynlib_qtof.yaml"
#' )
#' }
#'
#' @author Ahlam Mentag, Rebecca Dauwe
#' @export
validate_dynlib_schema <- function(db_file, schema_file = "dynlib_ftms.yaml") {
  schema <- yaml::read_yaml(schema_file)
  if (!is.list(schema$tables) || !length(schema$tables)) {
    stop("The schema must define at least one table.", call. = FALSE)
  }
  
  db_file <- normalizePath(db_file, mustWork = TRUE)
  con <- DBI::dbConnect(
    RSQLite::SQLite(),
    dbname = db_file,
    flags = RSQLite::SQLITE_RO
  )
  on.exit(DBI::dbDisconnect(con))
  DBI::dbBegin(con)
  
  issues <- data.frame(
    database = character(),
    table = character(),
    column = character(),
    issue = character(),
    expected = character(),
    observed = character(),
    repair_hint = character()
  )
  
  add <- function(table, column, issue, expected, observed,
                  repair_hint = NA_character_) {
    issues[nrow(issues) + 1L, ] <<- list(
      db_file, table, column, issue,
      toString(expected), toString(observed), repair_hint
    )
  }
  
  query <- function(sql, ...) DBI::dbGetQuery(con, sql, ...)
  
  pragma <- function(name, object) {
    query(paste0("SELECT * FROM pragma_", name, "(?)"), params = list(object))
  }
  
  same_names <- function(actual, expected) {
    identical(tolower(actual), tolower(unlist(expected, use.names = FALSE)))
  }
  
  tables <- query("SELECT name FROM sqlite_schema WHERE type = 'table'")$name
  
  for (table in names(schema$tables)) {
    spec <- schema$tables[[table]]
    if (!tolower(table) %in% tolower(tables)) {
      if (isTRUE(spec$required)) {
        add(table, "", "missing_table", "table present", "absent")
      }
      next
    }
    
    cols <- pragma("table_xinfo", table)
    
    for (column in names(spec$columns)) {
      rule <- spec$columns[[column]]
      i <- match(tolower(column), tolower(cols$name))
      
      if (is.na(i)) {
        if (isTRUE(rule$required)) {
          hint <- rule$missing_column_hint
          if (is.null(hint)) hint <- NA_character_
          add(table, column, "missing_column", rule$type, "absent", hint)
        }
        next
      }
      
      actual <- cols[i, ]
      if (!identical(toupper(trimws(actual$type)), toupper(rule$type))) {
        add(table, column, "declared_type", rule$type, actual$type)
      }
      if (!is.null(rule$not_null_declared) &&
          !identical(as.logical(actual$notnull), rule$not_null_declared)) {
        add(
          table, column, "not_null_declaration",
          rule$not_null_declared, as.logical(actual$notnull)
        )
      }
      if (!is.null(rule$default_sql) &&
          !identical(actual$dflt_value, rule$default_sql)) {
        add(table, column, "default_sql", rule$default_sql, actual$dflt_value)
      }
    }
    
    pk <- cols[cols$pk > 0L, ]
    pk <- pk$name[order(pk$pk)]
    if (!is.null(spec$primary_key) && !same_names(pk, spec$primary_key)) {
      add(table, "", "primary_key", spec$primary_key, pk)
    }
    
    if (length(spec$unique_keys)) {
      indexes <- pragma("index_list", table)
      unique_indexes <- indexes$name[indexes$unique == 1L & indexes$partial == 0L]
      
      keys <- lapply(unique_indexes, function(index) {
        fields <- pragma("index_info", index)
        fields$name[order(fields$seqno)]
      })
      
      for (key in spec$unique_keys) {
        if (!all(tolower(unlist(key)) %in% tolower(cols$name))) next
        
        if (!same_names(pk, key) &&
            !any(vapply(keys, same_names, logical(1), key))) {
          add(table, toString(key), "missing_unique_key", key, "absent")
        }
      }
    }
    
    if (length(spec$foreign_keys)) {
      fk <- pragma("foreign_key_list", table)
      groups <- split(fk, fk$id)
      
      for (key in spec$foreign_keys) {
        matches <- vapply(groups, function(group) {
          group <- group[order(group$seq), ]
          parent <- group$table[[1L]]
          
          if (tolower(parent) != tolower(key$references$table) ||
              !same_names(group$from, key$columns)) {
            return(FALSE)
          }
          
          target <- group$to
          if (all(is.na(target))) {
            parent_cols <- pragma("table_xinfo", parent)
            parent_pk <- parent_cols[parent_cols$pk > 0L, ]
            target <- parent_pk$name[order(parent_pk$pk)]
          }
          
          same_names(target, key$references$columns) &&
            (is.null(key$on_delete) || group$on_delete[[1L]] == key$on_delete) &&
            (is.null(key$on_update) || group$on_update[[1L]] == key$on_update)
        }, logical(1))
        
        if (!any(matches)) {
          target <- paste0(
            key$references$table, "(", toString(key$references$columns), ")"
          )
          add(
            table, toString(key$columns), "missing_foreign_key",
            target, "absent or different"
          )
        }
      }
    }
  }
  
  DBI::dbCommit(con)
  issues
}