#' @title Merge two SQLite spectral databases
#'
#' @description
#' Merges two SQLite databases containing mass spectrometry data into a
#' single output database. Tables present in both databases are merged,
#' while tables present in only one database are copied to the output.
#' If the same table contains different columns between databases, all
#' columns are retained and missing values are filled with `NA`.
#'
#' Identifier columns (`expid`, `compound_id`, `spectrum_id`, and `peak_id`)
#' from the additional database are shifted when necessary to avoid ID
#' conflicts.
#'
#' Retention times (`rtime` and `retention_time`) from the additional
#' database can optionally be converted from seconds to minutes.
#'
#' the merge also added the "annotation_status" column if it does not exist
#' for both databases and define its value based on the name column of each
#' compound.
#' 
#' @param main_db `Character(1)`. Path to the primary SQLite database.
#'
#' @param add_db `Character(1)`. Path to the SQLite database to add to
#'   the primary database.
#'
#' @param output_db `Character(1)`. Path where the merged SQLite database
#'   will be written.
#'
#' @param convert_add_rt `Logical(1)`. If `TRUE`, retention times
#'   (`rtime` and `retention_time`) from `add_db` are converted from
#'   seconds to minutes by dividing them by 60. Default is `FALSE`.
#'
#' @param database_name Optional name for the merged database. By default,
#'   keep the name in `main_db`'s metadata `source` row. Supply a name if
#'   the main database has no usable source or has several distinct sources.
#'
#' @return No value is returned. The merged SQLite database is written
#'   to `output_db`, and progress messages are printed during execution.
#'
#' @import DBI
#' @import RSQLite
#' @import dplyr
#'
#' @author Ahlam Mentag
#'
#' @export
merge_databases <- function(
    main_db,
    add_db,
    output_db,
    convert_add_rt = FALSE,
    database_name = NULL
) {
  
  
  
  input_paths <- normalizePath(c(main_db, add_db), mustWork = TRUE)
  output_path <- normalizePath(output_db, mustWork = FALSE)
  if (.Platform$OS.type == "windows") {
    input_paths <- tolower(input_paths)
    output_path <- tolower(output_path)
  }
  if (output_path %in% input_paths) {
    stop("The output database must be separate from both inputs.")
  }
  
  con_main <- DBI::dbConnect(RSQLite::SQLite(), main_db)
  on.exit(DBI::dbDisconnect(con_main), add = TRUE)
  
  if (is.null(database_name)) {
    if (!DBI::dbExistsTable(con_main, "metadata") ||
        !all(c("name", "value") %in% DBI::dbListFields(con_main, "metadata"))) {
      stop("The main database has no usable metadata. Supply database_name.")
    }
    sources <- DBI::dbGetQuery(con_main, "
      SELECT value FROM metadata WHERE lower(trim(name)) = 'source'
    ")$value
    sources <- unique(trimws(as.character(sources)))
    sources <- sources[!is.na(sources) & !toupper(sources) %in% c("", "NULL", "NA", "N/A")]
    if (length(sources) != 1L) {
      stop("The main database must have one distinct source name. Supply database_name.")
    }
    database_name <- sources[[1L]]
  }
  
  if (!is.character(database_name) || length(database_name) != 1L ||
      is.na(database_name) || toupper(trimws(database_name)) %in% c("", "NULL", "NA", "N/A")) {
    stop("Supply a non-empty database_name.")
  }
  database_name <- trimws(database_name)
  
  con_add <- DBI::dbConnect(RSQLite::SQLite(), add_db)
  on.exit(DBI::dbDisconnect(con_add), add = TRUE)
  
  if (file.exists(output_db)) {
    
    con_test <- tryCatch(
      DBI::dbConnect(RSQLite::SQLite(), output_db),
      error = function(e) NULL
    )
    
    if (!is.null(con_test)) {
      
      DBI::dbDisconnect(con_test)
      
      if (!file.remove(output_db)) {
        stop("Could not remove existing output database.")
      }
      
    } else {
      stop("Output database is locked. Close all connections first.")
    }
  }
  
  con_out <- DBI::dbConnect(RSQLite::SQLite(), output_db)
  on.exit(DBI::dbDisconnect(con_out), add = TRUE)
  
  tables_main <- setdiff(
    DBI::dbListTables(con_main),
    "sqlite_sequence"
  )
  
  tables_add <- setdiff(
    DBI::dbListTables(con_add),
    "sqlite_sequence"
  )
  
  
  all_table_names <- unique(
    tolower(c(
      tables_main,
      tables_add
    ))
  )
  
  
  
  
  find_table <- function(tables_vec, tbl_name) {
    
    hit <- tables_vec[
      tolower(tables_vec) == tolower(tbl_name)
    ]
    
    if (length(hit) == 0) {
      return(NULL)
    }
    
    hit[[1]]
  }
  
  
  
  
  safe_read <- function(
    con,
    tables_vec,
    tbl_name
  ) {
    
    real_name <- find_table(
      tables_vec,
      tbl_name
    )
    
    if (is.null(real_name)) {
      return(NULL)
    }
    
    DBI::dbReadTable(
      con,
      real_name
    )
  }
  
  
  # Get SQLite table information
  
  get_table_info <- function(
    con,
    tables_vec,
    tbl_name
  ) {
    
    real_name <- find_table(
      tables_vec,
      tbl_name
    )
    
    if (is.null(real_name)) {
      return(NULL)
    }
    
    DBI::dbGetQuery(
      con,
      paste0(
        "PRAGMA table_info(",
        DBI::dbQuoteIdentifier(
          con,
          real_name
        ),
        ")"
      )
    )
  }
  
  
  # Determine SQLite column type
  
  get_column_type <- function(
    col,
    info_main,
    info_add
  ) {
    
    # Prefer type from MAIN database
    if (!is.null(info_main)) {
      
      idx <- which(
        tolower(info_main$name) ==
          tolower(col)
      )
      
      if (length(idx) > 0) {
        
        tp <- info_main$type[idx[1]]
        
        if (
          !is.na(tp) &&
          nzchar(tp)
        ) {
          return(tp)
        }
      }
    }
    
    
    # Otherwise use ADD database
    if (!is.null(info_add)) {
      
      idx <- which(
        tolower(info_add$name) ==
          tolower(col)
      )
      
      if (length(idx) > 0) {
        
        tp <- info_add$type[idx[1]]
        
        if (
          !is.na(tp) &&
          nzchar(tp)
        ) {
          return(tp)
        }
      }
    }
    
    
    # Fallback
    "TEXT"
  }
  
  
  
  # Preserve assigned statuses and infer values for older compound tables.
  initialize_annotation_status <- function(compounds) {
    if (is.null(compounds)) return(NULL)
    
    if (!"annotation_status" %in% names(compounds)) {
      compounds$annotation_status <- rep(NA_character_, nrow(compounds))
    }
    status <- as.character(compounds$annotation_status)
    unset <- is.na(status) | trimws(status, whitespace = "[\\h\\v]") == ""
    if (any(unset)) {
      name <- compounds$name
      if (is.null(name)) name <- rep(NA_character_, nrow(compounds))
      name <- trimws(as.character(name[unset]), whitespace = "[\\h\\v]")
      missing_name <- is.na(name) | toupper(name) %in% c("", "NULL", "NA", "N/A")
      status[unset] <- ifelse(missing_name, "missing",
                              ifelse(startsWith(name, "!"), "provisional", "curated"))
    }
    compounds$annotation_status <- status
    compounds
  }
  
  # PRAGMA reports one row per column in a foreign key.
  foreign_keys <- function(con, table) {
    if (is.null(table)) return(list())
    quoted <- DBI::dbQuoteIdentifier(con, table)
    info <- DBI::dbGetQuery(con, paste0("PRAGMA foreign_key_list(", quoted, ")"))
    keys <- split(info[, setdiff(names(info), "id"), drop = FALSE], info$id)
    lapply(keys, function(key) {
      key <- key[order(key$seq), , drop = FALSE]
      rownames(key) <- NULL
      key
    })
  }
  
  primary_key <- function(info) {
    if (is.null(info)) return(character())
    cols <- info[info$pk > 0L, , drop = FALSE]
    cols$name[order(cols$pk)]
  }
  
  quote_names <- function(columns) {
    paste(DBI::dbQuoteIdentifier(con_out, columns), collapse = ", ")
  }
  
  foreign_key_sql <- function(key) {
    target <- quote_names(key$table[[1L]])
    if (all(!is.na(key$to))) {
      target <- paste0(target, " (", quote_names(key$to), ")")
    }
    paste0(
      "FOREIGN KEY (", quote_names(key$from), ") REFERENCES ", target,
      " ON UPDATE ", key$on_update[[1L]],
      " ON DELETE ", key$on_delete[[1L]]
    )
  }
  
  # Create output table using UNION of columns
  
  create_union_table <- function(
    con_out,
    tbl_name,
    tbl_main,
    tbl_add,
    info_main,
    info_add,
    keys
  ) {
    
    columns <- union(
      if (!is.null(tbl_main)) {
        names(tbl_main)
      } else {
        character()
      },
      if (!is.null(tbl_add)) {
        names(tbl_add)
      } else {
        character()
      }
    )
    
    
    if (length(columns) == 0) {
      stop(
        "Table ",
        tbl_name,
        " has no columns."
      )
    }
    
    
    definitions <- vapply(
      columns,
      function(col) {
        
        if (tolower(tbl_name) == "ms_compound" && col == "annotation_status") {
          return(paste(
            col, "TEXT NOT NULL DEFAULT 'missing'",
            "CHECK (annotation_status IN ('missing', 'provisional', 'curated'))"
          ))
        }
        type <- get_column_type(
          col,
          info_main,
          info_add
        )
        
        paste(
          DBI::dbQuoteIdentifier(
            con_out,
            col
          ),
          type,
          if (any(vapply(list(info_main, info_add), function(info) {
            any(info$name == col & info$pk > 0L & info$notnull == 1L)
          }, logical(1)))) "NOT NULL" else ""
        )
      },
      character(1)
    )
    
    
    pk_main <- primary_key(info_main)
    pk_add <- primary_key(info_add)
    if (length(pk_main) && length(pk_add) &&
        !identical(tolower(pk_main), tolower(pk_add))) {
      stop("Incompatible primary keys in table ", tbl_name, ".")
    }
    pk <- if (length(pk_main)) pk_main else pk_add
    if (length(pk)) {
      definitions <- c(definitions, paste0("PRIMARY KEY (", quote_names(pk), ")"))
    }
    definitions <- c(definitions, unique(vapply(keys, foreign_key_sql, character(1))))
    
    sql <- paste0(
      "CREATE TABLE ",
      DBI::dbQuoteIdentifier(
        con_out,
        tbl_name
      ),
      " (\n",
      paste(
        definitions,
        collapse = ",\n"
      ),
      "\n)"
    )
    
    
    DBI::dbExecute(
      con_out,
      sql
    )
  }
  
  
  #  Harmonize columns
  
  harmonize_columns <- function(
    main_df,
    add_df
  ) {
    
    all_cols <- union(
      if (!is.null(main_df)) {
        names(main_df)
      } else {
        character()
      },
      if (!is.null(add_df)) {
        names(add_df)
      } else {
        character()
      }
    )
    
    
    # Add missing columns to MAIN
    if (!is.null(main_df)) {
      
      missing_main <- setdiff(
        all_cols,
        names(main_df)
      )
      
      for (col in missing_main) {
        main_df[[col]] <- NA
      }
      
      main_df <- main_df[
        ,
        all_cols,
        drop = FALSE
      ]
    }
    
    
    # Add missing columns to ADD
    if (!is.null(add_df)) {
      
      missing_add <- setdiff(
        all_cols,
        names(add_df)
      )
      
      for (col in missing_add) {
        add_df[[col]] <- NA
      }
      
      add_df <- add_df[
        ,
        all_cols,
        drop = FALSE
      ]
    }
    
    
    list(
      main = main_df,
      add = add_df
    )
  }
  
  
  #  Normalize R column types
  
  normalize_types <- function(
    main_df,
    add_df
  ) {
    
    if (
      is.null(main_df) ||
      is.null(add_df)
    ) {
      
      return(
        list(
          main = main_df,
          add = add_df
        )
      )
    }
    
    
    common <- intersect(
      names(main_df),
      names(add_df)
    )
    
    
    for (col in common) {
      
      # Compound IDs are stored as character
      if (
        tolower(col) %in%
        "compound_id"
      ) {
        
        main_df[[col]] <-
          as.character(main_df[[col]])
        
        add_df[[col]] <-
          as.character(add_df[[col]])
        
        next
      }
      
      
      # Character has priority
      if (
        is.character(main_df[[col]]) ||
        is.character(add_df[[col]])
      ) {
        
        main_df[[col]] <-
          as.character(main_df[[col]])
        
        add_df[[col]] <-
          as.character(add_df[[col]])
        
      } else if (
        is.numeric(main_df[[col]]) ||
        is.numeric(add_df[[col]])
      ) {
        
        main_df[[col]] <-
          as.numeric(main_df[[col]])
        
        add_df[[col]] <-
          as.numeric(add_df[[col]])
      }
    }
    
    
    list(
      main = main_df,
      add = add_df
    )
  }
  
  
  #  Compute ID shifts
  
  compute_shift <- function(
    table,
    key
  ) {
    
    main_tbl <- safe_read(
      con_main,
      tables_main,
      table
    )
    
    add_tbl <- safe_read(
      con_add,
      tables_add,
      table
    )
    
    
    if (
      is.null(main_tbl) ||
      is.null(add_tbl)
    ) {
      return(0L)
    }
    
    
    if (
      !key %in% names(main_tbl) ||
      !key %in% names(add_tbl)
    ) {
      return(0L)
    }
    
    
    main_val <- suppressWarnings(
      as.integer(
        main_tbl[[key]]
      )
    )
    
    add_val <- suppressWarnings(
      as.integer(
        add_tbl[[key]]
      )
    )
    
    
    main_val <- main_val[
      !is.na(main_val)
    ]
    
    add_val <- add_val[
      !is.na(add_val)
    ]
    
    
    if (
      length(main_val) == 0 ||
      length(add_val) == 0
    ) {
      return(0L)
    }
    
    
    as.integer(
      max(main_val) +
        1L -
        min(add_val)
    )
  }
  
  
  #  Calculate shifts
  
  spectrum_shift <- compute_shift(
    "msms_spectrum",
    "spectrum_id"
  )
  
  peak_shift <- compute_shift(
    "msms_spectrum_peak",
    "peak_id"
  )
  
  compound_shift <- compute_shift(
    "ms_compound",
    "compound_id"
  )
  
  experiment_shift <- compute_shift(
    "experiment",
    "expid"
  )
  
  
  cat(
    "\nID shifts:\n"
  )
  
  cat(
    " spectrum_id :",
    spectrum_shift,
    "\n"
  )
  
  cat(
    " peak_id     :",
    peak_shift,
    "\n"
  )
  
  cat(
    " compound_id :",
    compound_shift,
    "\n"
  )
  
  cat(
    " expid       :",
    experiment_shift,
    "\n\n"
  )
  
  
  shifts <- c(
    spectrum_id = spectrum_shift, peak_id = peak_shift,
    compound_id = compound_shift, expid = experiment_shift
  )
  parent_tables <- c(
    spectrum_id = "msms_spectrum", peak_id = "msms_spectrum_peak",
    compound_id = "ms_compound", expid = "experiment"
  )
  
  shift_ids <- function(df, keys) {
    if (is.null(df)) return(NULL)
    
    column_shifts <- shifts[intersect(names(shifts), names(df))]
    fk_shifts <- numeric()
    for (key in keys) {
      target_table <- tolower(key$table[[1L]])
      ref_cols <- key$to
      if (all(is.na(ref_cols))) {
        ref_cols <- primary_key(get_table_info(con_add, tables_add, target_table))
        if (!length(ref_cols)) {
          ref_cols <- primary_key(get_table_info(con_main, tables_main, target_table))
        }
      }
      if (length(ref_cols) != nrow(key)) {
        stop("Cannot resolve the referenced primary key of ", target_table, ".")
      }
      for (i in seq_len(nrow(key))) {
        col <- key$from[[i]]
        if (!col %in% names(df)) next
        ref <- tolower(ref_cols[[i]])
        delta <- 0L
        if (ref %in% names(parent_tables) && parent_tables[[ref]] == target_table) {
          delta <- shifts[[ref]]
        }
        if (col %in% names(fk_shifts) && fk_shifts[[col]] != delta) {
          stop("Conflicting foreign-key shifts for ", col, ".")
        }
        fk_shifts[col] <- delta
      }
    }
    column_shifts[names(fk_shifts)] <- fk_shifts
    for (col in names(column_shifts)) {
      delta <- column_shifts[[col]]
      if (delta == 0L) next
      original <- df[[col]]
      shifted <- suppressWarnings(as.integer(original) + delta)
      if (any(is.na(shifted) & !is.na(original))) {
        stop("Unable to shift IDs in column ", col, ".")
      }
      df[[col]] <- if (is.character(original)) as.character(shifted) else shifted
    }
    df
  }
  
  # Parents and children can arrive in any order. Validate before committing.
  DBI::dbExecute(con_out, "PRAGMA foreign_keys = OFF")
  DBI::dbBegin(con_out)
  
  # Process every table
  
  for (tbl_lower in all_table_names) {
    
    main_name <- find_table(
      tables_main,
      tbl_lower
    )
    
    add_name <- find_table(
      tables_add,
      tbl_lower
    )
    
    
    # Prefer MAIN table name
    if (!is.null(main_name)) {
      tbl_name <- main_name
    } else {
      tbl_name <- add_name
    }
    
    
    cat(
      "\nProcessing:",
      tbl_name,
      "\n"
    )
    
    
    # Read tables
    
    tbl_main <- safe_read(
      con_main,
      tables_main,
      tbl_name
    )
    
    tbl_add <- safe_read(
      con_add,
      tables_add,
      tbl_name
    )
    
    
    info_main <- get_table_info(
      con_main,
      tables_main,
      tbl_name
    )
    
    info_add <- get_table_info(
      con_add,
      tables_add,
      tbl_name
    )
    
    
    # Shift IDs from ADD database
    
    keys_main <- foreign_keys(con_main, main_name)
    keys_add <- foreign_keys(con_add, add_name)
    keys <- c(keys_main, keys_add)
    tbl_add <- shift_ids(tbl_add, keys)
    
    
    # Convert ADD retention time from seconds -> minutes
    
    if (
      convert_add_rt &&
      !is.null(tbl_add)
    ) {
      
      if ("rtime" %in% names(tbl_add)) {
        
        tbl_add$rtime <-
          as.numeric(
            tbl_add$rtime
          ) / 60
      }
      
      
      if ("retention_time" %in% names(tbl_add)) {
        
        tbl_add$retention_time <-
          as.numeric(
            tbl_add$retention_time
          ) / 60
      }
    }
    
    
    if (tolower(tbl_name) == "ms_compound") {
      tbl_main <- initialize_annotation_status(tbl_main)
      tbl_add <- initialize_annotation_status(tbl_add)
    }
    
    fixed_cols <- harmonize_columns(
      tbl_main,
      tbl_add
    )
    
    tbl_main <- fixed_cols$main
    tbl_add  <- fixed_cols$add
    
    
    
    fixed_types <- normalize_types(
      tbl_main,
      tbl_add
    )
    
    tbl_main <- fixed_types$main
    tbl_add  <- fixed_types$add
    
    
    
    create_union_table(
      con_out,
      tbl_name,
      tbl_main,
      tbl_add,
      info_main,
      info_add,
      keys
    )
    
    
    if (
      !is.null(tbl_main) &&
      nrow(tbl_main) > 0
    ) {
      
      DBI::dbAppendTable(
        con_out,
        tbl_name,
        tbl_main
      )
    }
    
    
    
    if (
      !is.null(tbl_add) &&
      nrow(tbl_add) > 0
    ) {
      
      DBI::dbAppendTable(
        con_out,
        tbl_name,
        tbl_add
      )
    }
    
    
    
    if (
      !is.null(tbl_main) &&
      !is.null(tbl_add)
    ) {
      
      cat(
        "Merged:",
        tbl_name,
        "| main:",
        nrow(tbl_main),
        "| add:",
        nrow(tbl_add),
        "| total:",
        nrow(tbl_main) + nrow(tbl_add),
        "\n"
      )
      
    } else if (!is.null(tbl_main)) {
      
      cat(
        "Only in MAIN:",
        tbl_name,
        "| rows:",
        nrow(tbl_main),
        "\n"
      )
      
    } else {
      
      cat(
        "Only in ADD:",
        tbl_name,
        "| rows:",
        nrow(tbl_add),
        "\n"
      )
    }
  }
  
  
  # Explicit foreign keys may reference a UNIQUE key instead of a primary key.
  # Recover those parent keys from the input schemas.
  for (table in all_table_names) {
    keys <- c(
      foreign_keys(con_main, find_table(tables_main, table)),
      foreign_keys(con_add, find_table(tables_add, table))
    )
    for (key in keys) {
      if (anyNA(key$to)) next
      parent <- key$table[[1L]]
      pk <- primary_key(get_table_info(con_out, DBI::dbListTables(con_out), parent))
      if (length(pk) == length(key$to) &&
          setequal(tolower(pk), tolower(key$to))) next
      index_name <- paste0("merge_fk_", parent, "_", paste(
        vapply(tolower(key$to), function(col) {
          paste(as.integer(charToRaw(enc2utf8(col))), collapse = "-")
        }, character(1)), collapse = "_"
      ))
      DBI::dbExecute(con_out, paste0(
        "CREATE UNIQUE INDEX IF NOT EXISTS ", quote_names(index_name),
        " ON ", quote_names(parent), " (", quote_names(key$to), ")"
      ))
    }
  }
  
  # The source identifies the merged output. Retain the other metadata rows.
  DBI::dbExecute(con_out, "CREATE TABLE IF NOT EXISTS metadata (name TEXT, value TEXT)")
  DBI::dbExecute(con_out, "DELETE FROM metadata WHERE lower(trim(name)) = 'source'")
  DBI::dbExecute(
    con_out,
    "INSERT INTO metadata (name, value) VALUES ('source', ?)",
    params = list(database_name)
  )
  
  violations <- DBI::dbGetQuery(con_out, "PRAGMA foreign_key_check")
  if (nrow(violations)) {
    stop(
      "Merged data violate a foreign key in ", violations$table[[1L]],
      " referencing ", violations$parent[[1L]], " (",
      nrow(violations), " violation(s))."
    )
  }
  DBI::dbCommit(con_out)
  DBI::dbExecute(con_out, "PRAGMA foreign_keys = ON")
  
  cat(
    "\n========================================\n",
    "Database merge completed.\n",
    "Output: ",
    output_db,
    "\n",
    "ADD RT conversion: ",
    ifelse(
      convert_add_rt,
      "seconds -> minutes",
      "none"
    ),
    "\n",
    "========================================\n",
    sep = ""
  )
}
