#' @title Read a compound alignment
#'
#' @description Validates the required TSV columns and resolves the reference
#' and target database paths.
#'
#' @param sqlite_dir Directory containing the SQLite files.
#' @param assoc_path Path to the tab-separated alignment file.
#' @return A list of alignment rows, database paths, and supporting column
#'   names.
#' @author Ahlam Mentag
#' @noRd
.transfer_alignment <- function(sqlite_dir, assoc_path) {
  Assoc <- utils::read.table(
    assoc_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
    colClasses = "character", check.names = FALSE, na.strings = character(),
    quote = "\"", comment.char = "", fill = TRUE
  )
  required <- c("ref_database", "target_database", "ref_compid", "target_compid")
  if (anyDuplicated(names(Assoc))) stop("Alignment column names must be unique.")
  absent <- setdiff(required, names(Assoc))
  if (length(absent)) stop("Missing alignment columns: ", paste(absent, collapse = ", "))
  
  Assoc[required] <- lapply(Assoc[required], trimws)
  ref_db <- unique(Assoc$ref_database)
  target_db <- unique(Assoc$target_database)
  if (length(ref_db) != 1L || length(target_db) != 1L) {
    stop("Association file must contain exactly one ref_database and one target_database.")
  }
  if (any(.transfer_missing_value(unlist(Assoc[required], use.names = FALSE)))) {
    stop("Alignment database, experiment, and compound identifiers must be present.")
  }
  cat("Reference database :", ref_db, "\n")
  cat("Target database    :", target_db, "\n")
  paths <- vapply(c(ref_db, target_db), function(db) {
    candidate <- file.path(sqlite_dir, db)
    if (!file.exists(candidate) && !grepl("\\.sqlite$", db, ignore.case = TRUE)) {
      candidate <- paste0(candidate, ".sqlite")
    }
    normalizePath(candidate, winslash = "/", mustWork = TRUE)
  }, character(1))
  list(rows = Assoc, ref_db = ref_db, target_db = target_db,
       files = unique(unname(paths)), supporting = setdiff(names(Assoc), c(required, "ref_expid", "target_expid")))
}

#' @title Prepare SQLite queries for annotation transfer
#'
#' @description Binds schema and snapshot queries to an open connection.
#' Snapshots include compound data, experiment metadata, and prior transfer
#' events.
#'
#' @param con Open SQLite connection, with the second database attached if
#'   needed.
#' @param alignment Parsed alignment returned by
#'   \code{.transfer_alignment()}.
#' @param structural Names of the transferable structural fields.
#' @return A list of schema names and query functions used by planning and
#'   writing.
#' @author Ahlam Mentag
#' @noRd
.transfer_database <- function(con, alignment, structural) {
  Assoc <- alignment$rows
  schemas <- c("main", "aligned")[seq_along(alignment$files)]
  target_schema <- schemas[length(schemas)]
  # Quote SQLite identifiers used in generated queries.
  quote_id <- function(x) as.character(DBI::dbQuoteIdentifier(con, x))
  # Qualify a table with its SQLite schema name.
  table_id <- function(schema, table) paste(schema, quote_id(table), sep = ".")
  # Return the column names of a table in the given schema.
  fields <- function(schema, table) {
    DBI::dbGetQuery(con, sprintf("PRAGMA %s.table_info(%s)", schema, quote_id(table)))$name
  }
  # Fetch matching rows in batches using bound identifiers.
  fetch <- function(table, select, key, values) {
    query <- paste("SELECT", select, "FROM", table, "WHERE")
    values <- unique(values)
    if (!length(values)) return(DBI::dbGetQuery(con, paste(query, "0")))
    chunks <- split(values, ceiling(seq_along(values) / 500L))
    do.call(rbind, lapply(chunks, function(chunk) {
      placeholders <- paste(rep("?", length(chunk)), collapse = ",")
      sql <- sprintf("%s %s IN (%s)", query, quote_id(key), placeholders)
      DBI::dbGetQuery(con, sql, params = as.list(unname(chunk)))
    }))
  }
  # Read transfer snapshots for the requested compounds, newest first.
  read_events <- function(schema, ids) {
    events <- list()
    history_fields <- fields(schema, "annotation_history")
    if (length(history_fields)) {
      legacy <- if ("annotation_events" %in% history_fields) "annotation_events" else "NULL"
      rows <- fetch(table_id(schema, "annotation_history"),
                    paste("CAST(compound_id AS TEXT) AS recipient_id, annotation_id, date,",
                          "CASE WHEN type = 'alignment' THEN description END AS description,",
                          legacy, "AS legacy_events"),
                    "compound_id", ids)
      newest <- order(as.Date(rows$date, format = "%d/%m/%Y"), rows$annotation_id, decreasing = TRUE)
      for (i in newest) {
        id <- rows$recipient_id[i]
        payload <- c(rows$description[i], rows$legacy_events[i])
        lines <- unlist(strsplit(payload[!is.na(payload)], "\n", fixed = TRUE), use.names = FALSE)
        for (line in rev(lines)) {
          event <- tryCatch(jsonlite::fromJSON(line), error = function(e) NULL)
          if (is.list(event) && identical(event$type, "alignment") &&
              is.character(event$before_annotation) && is.character(event$after_annotation)) {
            events[[id]] <- c(events[[id]], list(event))
          }
        }
      }
    }
    
    # Read old snapshots when an earlier version has already transferred names.
    old_table <- "annotation_transfer_event"
    if (length(fields(schema, old_table))) {
      old <- fetch(table_id(schema, old_table),
                   "event_id, recipient_id, before_annotation, after_annotation",
                   "recipient_id", ids)
      for (i in order(old$event_id, decreasing = TRUE)) {
        id <- as.character(old$recipient_id[i])
        events[[id]] <- c(events[[id]], list(as.list(old[i, , drop = FALSE])))
      }
    }
    events
  }
  compound_fields <- c("compound_id", "compound_accession", "expid", "name", structural)
  
  # Read compound rows, experiment metadata, and prior events for one schema.
  read_snapshot <- function(schema) {
    ids <- c(if (schema == "main") Assoc$ref_compid,
             if (schema == target_schema) Assoc$target_compid)
    cols <- fields(schema, "ms_compound")
    absent <- setdiff(compound_fields, cols)
    if (length(absent)) stop("Missing ms_compound columns in ", schema, ": ", paste(absent, collapse = ", "))
    if (!"annotation_status" %in% cols) {
      stop("ms_compound.annotation_status is missing in ", schema,
           ". Run add_annotation_status_SQL() before transferring annotations.")
    }
    ids_as_text <- c("compound_id", "expid")
    compound_select <- paste(c(sprintf("CAST(%s AS TEXT) AS %s", ids_as_text, ids_as_text),
                               quote_id(setdiff(compound_fields, ids_as_text)),
                               "annotation_status"), collapse = ", ")
    compounds <- fetch(table_id(schema, "ms_compound"), compound_select, "compound_id", ids)
    if (any(!compounds$annotation_status %in% c("missing", "provisional", "curated")) ||
        any(compounds$annotation_status != "missing" & .transfer_missing_value(compounds$name))) {
      stop("Invalid annotation status or missing annotated name in ", schema, ".")
    }
    
    experiment_fields <- fields(schema, "experiment")
    if (!length(experiment_fields)) stop("Table experiment is missing from ", schema, ".")
    aliases <- list(
      expid = c("expid", "experiment_id"),
      experiment_accession = c("experiment_accession", "exp_accession", "accession"),
      machine = c("machine", "instrument"),
      mode = c("mode", "ion_mode", "ionization_mode", "polarity")
    )
    exp_cols <- vapply(names(aliases), function(key) {
      candidates <- intersect(aliases[[key]], experiment_fields)
      if (!length(candidates)) {
        stop("Missing ", key, " in ", schema, ".experiment. Expected ",
             paste(aliases[[key]], collapse = " or "), ".")
      }
      candidates[1L]
    }, character(1))
    exp_select <- paste(sprintf("CAST(%s AS TEXT) AS %s",
                                quote_id(exp_cols), quote_id(names(exp_cols))), collapse = ", ")
    experiments <- fetch(
      table_id(schema, "experiment"), exp_select, exp_cols[["expid"]], compounds$expid[!is.na(compounds$expid)]
    )
    if (anyDuplicated(experiments$expid)) stop("Duplicate experiment IDs in ", schema, ".")
    list(compounds = compounds, experiments = experiments, events = read_events(schema, ids))
  }
  list(schemas = schemas, target_schema = target_schema, read_snapshot = read_snapshot,
       quote_id = quote_id, table_id = table_id)
}

# Strip generated wrappers while preserving the compound name and its qualifiers.
.transfer_label_key <- function(name) {
  name <- .transfer_normalize(name)
  name <- sub("^! (.*) ! [^!]+ ! [^!]+$", "\\1", name)
  number <- "[+-]?(?:[0-9]+(?:[.][0-9]*)?|[.][0-9]+)(?:[eE][+-]?[0-9]+)?"
  name <- sub(paste0("^![0-9]+!", number, "!"), "", name, perl = TRUE)
  .transfer_normalize(gsub("[\\h\\v]+", " ", name, perl = TRUE))
}

#' @title Plan bidirectional annotation transfers
#'
#' @description Evaluates both directions of each alignment against the same
#' starting snapshots and resolves competing proposals before any write.
#'
#' @param db Query functions and schema names returned by
#'   \code{.transfer_database()}.
#' @param alignment Parsed alignment and supporting columns.
#' @param structural Names of the structural fields to compare.
#' @return A list of preview tables, proposed writes, and the snapshots used.
#' @author Ahlam Mentag
#' @noRd
.transfer_plan <- function(db, alignment, structural) {
  snapshots <- setNames(lapply(db$schemas, db$read_snapshot), db$schemas)
  Assoc <- alignment$rows
  category_names <- c(
    "missing_source", "provisional_to_missing", "curated_to_missing",
    "provisional_to_provisional", "curated_to_provisional",
    "provisional_to_curated", "curated_to_curated"
  )
  report_fields <- c("database", "expid", "experiment", "compound_id",
                     "compound_accession", "name", "status")
  report_columns <- c(paste0("source_", report_fields), paste0("recipient_", report_fields),
                      "transferred_name", "reason")
  # Find and verify one compound, including its current and pre-transfer annotations.
  get_compound <- function(schema, db, expid, id, index) {
    snapshot <- snapshots[[schema]]
    cmp <- snapshot$compounds
    row <- match(id, cmp$compound_id)
    actual_expid <- cmp$expid[row]
    exp_row <- match(actual_expid, snapshot$experiments$expid)
    if (is.na(row) || is.na(exp_row) || (!is.null(expid) && !isTRUE(actual_expid == trimws(expid)))) {
      stop("Alignment row ", index, ": compound ", id, " in ", db,
           " could not be verified in experiment ",
           if (is.null(expid)) actual_expid else expid, ".")
    }
    current <- as.list(cmp[row, c("name", "annotation_status", structural), drop = FALSE])
    original <- current
    # Recover the local annotation before earlier transfers.
    events <- if (current$annotation_status == "provisional") snapshot$events[[id]]
    for (event in events) {
      if (!identical(event$after_annotation, .transfer_json(original))) break
      original <- jsonlite::fromJSON(event$before_annotation)
      original <- lapply(original, function(value) if (is.null(value)) NA else value)
    }
    list(schema = schema, db = db, id = id, expid = actual_expid,
         exp = as.list(snapshot$experiments[exp_row, , drop = FALSE]),
         accession = cmp$compound_accession[row], current = current, original = original)
  }
  # Normalize the structural fields for comparison.
  structure_values <- function(x) vapply(x[structural], .transfer_normalize, character(1))
  conflicts <- ambiguous <- proposals <- writes <- list()
  counts <- setNames(integer(length(category_names)), category_names)
  
  for (i in seq_len(nrow(Assoc))) {
    ref <- get_compound("main", alignment$ref_db, Assoc$ref_expid[i], Assoc$ref_compid[i], i)
    target <- get_compound(db$target_schema, alignment$target_db, Assoc$target_expid[i], Assoc$target_compid[i], i)
    if (ref$schema == target$schema && ref$id == target$id) next
    
    for (side in c("ref", "target")) {
      src <- if (side == "ref") ref else target
      dest <- if (side == "ref") target else ref
      s <- src$original
      d <- dest$current
      source_status <- s$annotation_status
      recipient_status <- d$annotation_status
      category <- if (source_status == "missing") "missing_source" else
        paste(source_status, "to", recipient_status, sep = "_")
      counts[category] <- counts[category] + 1L
      if (source_status == "missing") next
      
      report <- setNames(list(
        src$db, src$expid, src$exp$experiment_accession, src$id, src$accession,
        s$name, source_status, dest$db, dest$expid, dest$exp$experiment_accession,
        dest$id, dest$accession, d$name, recipient_status, NA_character_, ""
      ), report_columns)
      source_name <- .transfer_label_key(s$name)
      source_structure <- structure_values(s)
      different <- structural[which(source_structure != structure_values(d))]
      if (recipient_status == "curated" &&
          (!identical(source_name, .transfer_label_key(d$name)) || length(different))) {
        if (source_status == "curated") {
          reasons <- c(
            if (!identical(source_name, .transfer_label_key(d$name))) "Different curated names",
            if (length(different)) paste("Different", different)
          )
          report$reason <- paste(reasons, collapse = "; ")
          conflicts[[length(conflicts) + 1L]] <- report
        }
        next
      }
      
      provenance <- unlist(src$exp[c("machine", "mode", "experiment_accession")])
      if (any(.transfer_missing_value(c(provenance, src$accession, dest$exp$experiment_accession)))) {
        stop("Incomplete transfer provenance for alignment row ", i, ".")
      }
      report$transferred_name <- paste("!", s$name, "!", src$exp$machine,
                                       src$exp$mode, "!", src$exp$experiment_accession)
      proposed <- replace(s[structural], is.na(source_structure), NA)
      if (recipient_status == "provisional" && length(different))
        report$reason <- paste("Conflicting recipient structure:", paste(different, collapse = ", "))
      proposals[[length(proposals) + 1L]] <- list(
        src = src, dest = dest, report = report, structure = proposed,
        evidence = as.list(Assoc[i, alignment$supporting, drop = FALSE]),
        label_key = source_name, structure_key = source_structure
      )
    }
  }
  
  keys <- vapply(proposals, function(p) .transfer_json(list(p$dest$schema, p$dest$id)), character(1))
  for (group in split(proposals, keys)) {
    labels <- vapply(group, `[[`, character(1), "label_key")
    structures <- do.call(rbind, lapply(group, `[[`, "structure_key"))
    disagree <- any(vapply(seq_along(structural), function(j) {
      values <- structures[, j]
      length(unique(values[!is.na(values)])) > 1L
    }, logical(1)))
    reports <- lapply(group, `[[`, "report")
    if (length(unique(labels)) > 1L || disagree ||
        any(nzchar(vapply(reports, `[[`, character(1), "reason")))) {
      for (report in reports) {
        if (!nzchar(report$reason)) report$reason <- "Competing source annotations"
        ambiguous[[length(ambiguous) + 1L]] <- report
      }
      next
    }
    
    recipient <- group[[1L]]$dest
    history <- snapshots[[recipient$schema]]$events[[recipient$id]]
    current <- recipient$current
    label_key <- labels[[1L]]
    recorded_label <- function(event) {
      if (!is.null(event$annotation_label)) return(event$annotation_label)
      if (!is.null(event$transferred_name)) return(.transfer_label_key(event$transferred_name))
      NA_character_
    }
    # Count a historical label only if its full transfer text is still in the name.
    name_present <- label_key %in% .transfer_label_key(current$name) ||
      any(vapply(history, function(event) {
        label <- event$transferred_name
        !is.null(label) && !is.na(current$name) &&
          identical(recorded_label(event), label_key) &&
          (endsWith(paste0(" ", current$name), paste0(" ", label)) ||
             grepl(paste0(" ", label, " ! "), paste0(" ", current$name), fixed = TRUE))
      }, logical(1)))
    
    donors <- vapply(group, function(p) p$src$accession, character(1))
    for (donor in sort(unique(donors), method = "radix")) {
      same_source <- group[donors == donor]
      p <- same_source[[1L]]
      already_recorded <- any(vapply(history, function(event) {
        identical(event$type, "alignment") &&
          identical(event$source_compound_accession, donor) &&
          identical(event$recipient_compound_accession, recipient$accession) &&
          identical(recorded_label(event), label_key)
      }, logical(1)))
      if (already_recorded) next
      
      p$evidence <- unname(unique(lapply(same_source, `[[`, "evidence")))
      p$dest$current <- current
      after <- current
      reason <- "Record corroborating evidence"
      if (current$annotation_status != "curated") {
        missing_name <- current$annotation_status == "missing"
        if (missing_name || !name_present) {
          label <- p$report$transferred_name
          after$name <- if (missing_name) label else paste(current$name, label)
          reason <- if (missing_name) "Replace missing name" else "Append to provisional annotation"
          name_present <- TRUE
        }
        after$annotation_status <- "provisional"
        fill <- !is.na(p$structure) & (missing_name | is.na(structure_values(current)))
        after[structural[fill]] <- p$structure[fill]
        if (identical(reason, "Record corroborating evidence") &&
            !identical(.transfer_json(after), .transfer_json(current))) {
          reason <- "Fill missing structure and record corroborating evidence"
        }
      }
      p$after <- after
      p$report$reason <- reason
      writes[[length(writes) + 1L]] <- p
      current <- after
    }
  }
  
  empty_report <- as.data.frame(setNames(rep(list(character()), length(report_columns)),
                                         report_columns))
  reports <- list(transfers = lapply(writes, `[[`, "report"), conflicts = conflicts,
                  ambiguous = ambiguous)
  tables <- lapply(reports, function(rows) {
    if (length(rows)) do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
    else empty_report
  })
  result <- c(list(counts = data.frame(category = names(counts), n = unname(counts))), tables)
  list(result = result, writes = writes, snapshots = snapshots)
}

#' @title Write a checked annotation transfer plan
#'
#' @description Updates recipients and appends JSON events to their
#' annotation history. The caller manages the transaction.
#'
#' @param con Open writable SQLite connection.
#' @param db Query functions and schema names for \code{con}.
#' @param checked Transfer plan verified inside the write transaction.
#' @param structural Names of the structural fields that may be updated.
#' @author Ahlam Mentag
#' @noRd
.transfer_write <- function(con, db, checked, structural) {
  table_id <- db$table_id
  # Format a SQL statement and execute it with optional bound values.
  execute <- function(sql, ..., params = NULL) {
    DBI::dbExecute(con, sprintf(sql, ...), params = params)
  }
  quote_id <- db$quote_id
  recipients <- vapply(checked$writes, function(p) p$dest$schema, character(1))
  for (schema in unique(recipients)) .ensure_annotation_history(con, schema)
  
  date <- format(Sys.Date(), "%d/%m/%Y")
  for (p in checked$writes) {
    d <- p$dest
    s <- p$src
    transferred_fields <- structural[vapply(structural, function(field) {
      !identical(p$after[[field]], d$current[[field]])
    }, logical(1))]
    event <- .transfer_json(list(
      type = "alignment", date = date,
      source_database = s$db, source_machine = s$exp$machine,
      source_mode = s$exp$mode, source_experiment_accession = s$exp$experiment_accession,
      source_compound_accession = s$accession, recipient_compound_accession = d$accession,
      transferred_name = p$report$transferred_name, annotation_label = p$label_key,
      source_structure = p$structure,
      written_structure = p$after[transferred_fields],
      alignment = p$evidence,
      before_annotation = .transfer_json(d$current), after_annotation = .transfer_json(p$after)
    ))
    if (!identical(.transfer_json(p$after), .transfer_json(d$current))) {
      write_fields <- c("name", "annotation_status", transferred_fields)
      assignments <- paste(paste0(quote_id(write_fields), " = ?"), collapse = ", ")
      n <- execute("UPDATE %s SET %s WHERE compound_id = ? AND expid = ?",
                   table_id(d$schema, "ms_compound"), assignments,
                   params = c(unname(p$after[write_fields]), list(d$id, d$expid)))
      if (n != 1L) stop("Could not update the verified recipient ", d$id, ".")
    }
    
    execute(
      "INSERT INTO %s (expid, compound_id, date, type, description, annotation_events)
       VALUES (?, ?, ?, 'alignment', ?, ?)",
      table_id(d$schema, "annotation_history"),
      params = list(d$expid, d$id, date, p$report$transferred_name, event))
  }
}

#' @title Normalize names and structural values
#'
#' @description Trims surrounding whitespace and converts blank values to
#' \code{NA}.
#'
#' @param x Values to convert to character and trim.
#' @return A character vector in the original order.
#' @author Ahlam Mentag
#' @noRd
.transfer_normalize <- function(x) {
  x <- trimws(as.character(x), whitespace = "[\\h\\v]")
  x[x %in% ""] <- NA_character_
  x
}
#' @title Detect missing annotation text
#'
#' @description Recognizes blank values and the placeholders \code{NULL},
#' \code{NA}, and \code{N/A} regardless of case.
#'
#' @param x Values to check.
#' @return A logical vector indicating which values are missing.
#' @author Ahlam Mentag
#' @noRd
.transfer_missing_value <- function(x) {
  x <- .transfer_normalize(x)
  is.na(x) | toupper(x) %in% c("NULL", "NA", "N/A")
}
#' @title Serialize transfer data to JSON
#'
#' @description Encodes missing values as JSON null and retains numeric
#' precision for snapshot comparisons.
#'
#' @param x An annotation snapshot, event, or grouping key.
#' @return A character string containing JSON.
#' @author Ahlam Mentag
#' @noRd
.transfer_json <- function(x) {
  as.character(jsonlite::toJSON(x, auto_unbox = TRUE, na = "null", null = "null", digits = NA))
}

#' @title Prepare the annotation history table
#'
#' @description Creates or migrates the table to store one row per annotation
#' event. The caller manages the connection and transaction.
#'
#' @param con Open writable SQLite connection.
#' @param schema SQLite schema containing the table. Defaults to \code{main}.
#' @return Invisibly returns \code{NULL}.
#' @author Ahlam Mentag
#' @noRd
.ensure_annotation_history <- function(con, schema = "main") {
  schema <- as.character(DBI::dbQuoteIdentifier(con, schema))
  history <- paste0(schema, ".annotation_history")
  DBI::dbExecute(con, sprintf('
    CREATE TABLE IF NOT EXISTS %s (
      annotation_id INTEGER PRIMARY KEY AUTOINCREMENT, expid INTEGER,
      compound_id INTEGER NOT NULL REFERENCES ms_compound(compound_id),
      date TEXT NOT NULL, type TEXT, description TEXT, "references" TEXT,
      annotation_events TEXT
    )', history))
  
  columns <- DBI::dbGetQuery(con, sprintf("PRAGMA %s.table_info(annotation_history)", schema))$name
  if (!"references" %in% columns) {
    migration <- if ("reference" %in% columns) 'RENAME COLUMN "reference" TO "references"' else
      'ADD COLUMN "references" TEXT'
    DBI::dbExecute(con, paste("ALTER TABLE", history, migration))
  }
  if (!"annotation_events" %in% columns) {
    DBI::dbExecute(con, paste("ALTER TABLE", history, "ADD COLUMN annotation_events TEXT"))
  }
  
  # Older versions enforced one row per compound and date. Remove that rule.
  indexes <- DBI::dbGetQuery(con, sprintf("PRAGMA %s.index_list(annotation_history)", schema))
  daily <- vapply(indexes$name, function(index) {
    key <- DBI::dbGetQuery(con, sprintf("PRAGMA %s.index_info(%s)", schema,
                                        DBI::dbQuoteIdentifier(con, index)))$name
    identical(sort(key), c("compound_id", "date")) && length(key) == 2L
  }, logical(1)) & indexes$unique == 1L
  for (index in indexes$name[daily & indexes$origin == "c"]) {
    DBI::dbExecute(con, sprintf("DROP INDEX %s.%s", schema, DBI::dbQuoteIdentifier(con, index)))
  }
  
  if (any(daily & indexes$origin != "c")) {
    catalog <- paste0(schema, ".sqlite_master")
    objects <- DBI::dbGetQuery(con, sprintf("
      SELECT type, name, sql FROM %s
      WHERE tbl_name = 'annotation_history' COLLATE NOCASE AND sql IS NOT NULL", catalog))
    definition <- objects$sql[objects$type == "table"]
    migrated <- sub(
      ",[[:space:]]*UNIQUE[[:space:]]*[(][[:space:]]*compound_id[[:space:]]*,[[:space:]]*date[[:space:]]*[)]",
      "", definition, ignore.case = TRUE
    )
    if (identical(definition, migrated)) {
      stop("Could not remove the legacy compound/date constraint from annotation_history.")
    }
    
    replacement <- paste0(schema, ".annotation_history_migration")
    DBI::dbExecute(con, paste("CREATE TABLE", replacement, substring(migrated, regexpr("(", migrated, fixed = TRUE))))
    sequence <- paste0(schema, ".sqlite_sequence")
    old_seq <- DBI::dbGetQuery(con, paste(
      "SELECT seq FROM", sequence, "WHERE name = 'annotation_history'"
    ))$seq
    DBI::dbExecute(con, paste("INSERT INTO", replacement, "SELECT * FROM", history))
    DBI::dbExecute(con, paste("DROP TABLE", history))
    DBI::dbExecute(con, paste("ALTER TABLE", replacement, "RENAME TO annotation_history"))
    if (length(old_seq)) {
      DBI::dbExecute(con, paste(
        "INSERT INTO", sequence, "(name, seq)",
        "SELECT 'annotation_history', ? WHERE NOT EXISTS",
        "(SELECT 1 FROM", sequence, "WHERE name = 'annotation_history')"
      ), params = list(old_seq))
      DBI::dbExecute(con, paste(
        "UPDATE", sequence, "SET seq = max(seq, ?) WHERE name = 'annotation_history'"
      ), params = list(old_seq))
    }
    for (i in which(objects$type %in% c("index", "trigger"))) {
      sql <- sub(
        '^(CREATE[[:space:]]+(?:UNIQUE[[:space:]]+)?(?:INDEX|TRIGGER)[[:space:]]+)',
        paste0("\\1", schema, "."), objects$sql[i], ignore.case = TRUE, perl = TRUE
      )
      DBI::dbExecute(con, sql)
    }
  }
  invisible(NULL)
}

#' @title Preview or apply an annotation transfer
#'
#' @description Opens the databases read-only for a preview. When applying,
#' rechecks the reviewed plan under a write lock and rolls back if a write
#' fails.
#'
#' @param alignment Parsed alignment and resolved database paths.
#' @param previous Previously reviewed plan, or \code{NULL} for a preview.
#' @return A transfer plan in preview mode or the number of transfers
#'   committed.
#' @author Ahlam Mentag
#' @noRd
.transfer_run <- function(alignment, previous = NULL) {
  preview <- is.null(previous)
  flags <- if (preview) RSQLite::SQLITE_RO else RSQLite::SQLITE_RW
  con <- DBI::dbConnect(RSQLite::SQLite(), alignment$files[1L], flags = flags)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  if (length(alignment$files) == 2L) {
    DBI::dbExecute(con, "ATTACH DATABASE ? AS aligned", params = list(alignment$files[2L]))
  }
  
  structural <- c("formula", "exactmass", "smiles", "composition", "inchi", "inchikey")
  db <- .transfer_database(con, alignment, structural)
  if (preview) return(DBI::dbWithTransaction(con, .transfer_plan(db, alignment, structural)))
  
  DBI::dbExecute(con, "BEGIN IMMEDIATE")
  committed <- FALSE
  on.exit(if (!committed) DBI::dbExecute(con, "ROLLBACK"), add = TRUE, after = FALSE)
  checked <- .transfer_plan(db, alignment, structural)
  if (!identical(previous, checked)) {
    stop("The aligned data changed after preview. Run the transfer again.")
  }
  .transfer_write(con, db, checked, structural)
  DBI::dbExecute(con, "COMMIT")
  committed <- TRUE
  length(checked$writes)
}
