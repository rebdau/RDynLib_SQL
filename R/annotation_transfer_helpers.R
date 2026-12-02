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
#' @description Prepares queries that read the aligned compounds,
#' their experiment metadata, and prior transfer events. These records
#' capture the database state used to evaluate transfers in both directions.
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
    if ("annotation_events" %in% fields(schema, "annotation_history")) {
      rows <- fetch(table_id(schema, "annotation_history"),
                    "CAST(compound_id AS TEXT) AS recipient_id, date, annotation_events",
                    "compound_id", ids)
      newest <- order(as.Date(rows$date, format = "%d/%m/%Y"), decreasing = TRUE)
      for (i in newest[!is.na(rows$annotation_events[newest])]) {
        id <- rows$recipient_id[i]
        lines <- strsplit(rows$annotation_events[i], "\n", fixed = TRUE)[[1L]]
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
    has_status <- "annotation_status" %in% cols
    ids_as_text <- c("compound_id", "expid")
    compound_select <- paste(c(sprintf("CAST(%s AS TEXT) AS %s", ids_as_text, ids_as_text),
                               quote_id(setdiff(compound_fields, ids_as_text)),
                               if (has_status) "annotation_status"), collapse = ", ")
    compounds <- fetch(table_id(schema, "ms_compound"), compound_select, "compound_id", ids)
    if (!has_status) compounds$annotation_status <- .transfer_legacy_status(compounds$name)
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
    list(compounds = compounds, experiments = experiments, events = read_events(schema, ids),
         has_status = has_status)
  }
  list(schemas = schemas, target_schema = target_schema, read_snapshot = read_snapshot,
       quote_id = quote_id, table_id = table_id)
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
      if (source_status == "missing" ||
          (source_status == "provisional" && recipient_status == "curated")) next
      
      report <- setNames(list(
        src$db, src$expid, src$exp$experiment_accession, src$id, src$accession,
        s$name, source_status, dest$db, dest$expid, dest$exp$experiment_accession,
        dest$id, dest$accession, d$name, recipient_status, NA_character_, ""
      ), report_columns)
      source_name <- .transfer_normalize(s$name)
      source_structure <- structure_values(s)
      different <- structural[which(source_structure != structure_values(d))]
      if (recipient_status == "curated") {
        reasons <- if (identical(source_name, .transfer_normalize(d$name))) character() else "Different curated names"
        if (length(different)) reasons <- c(reasons, paste("Different", different))
        if (length(reasons)) {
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
        signature = .transfer_json(list(name = source_name, structure = source_structure))
      )
    }
  }
  
  keys <- vapply(proposals, function(p) .transfer_json(list(p$dest$schema, p$dest$id)), character(1))
  for (group in split(proposals, keys)) {
    signatures <- vapply(group, `[[`, character(1), "signature")
    reports <- lapply(group, `[[`, "report")
    if (length(unique(signatures)) > 1L ||
        any(nzchar(vapply(reports, `[[`, character(1), "reason")))) {
      for (report in reports) {
        if (!nzchar(report$reason)) report$reason <- "Competing source annotations"
        ambiguous[[length(ambiguous) + 1L]] <- report
      }
      next
    }
    
    # Equivalent proposals use a stable source independent of TSV row order.
    donor_keys <- vapply(group, function(p) {
      .transfer_json(list(p$src$exp$experiment_accession, p$src$accession, p$src$schema, p$src$id))
    }, character(1))
    best <- order(donor_keys, method = "radix")[1L]
    p <- group[[best]]
    p$evidence <- unname(unique(lapply(group[donor_keys == donor_keys[best]], `[[`, "evidence")))
    d <- p$dest$current
    label <- p$report$transferred_name
    # Match the label at the start, between suffixes, or at the end.
    label_present <- !is.na(d$name) && (
      endsWith(paste0(" ", d$name), paste0(" ", label)) ||
        grepl(paste0(" ", label, " ! "), paste0(" ", d$name), fixed = TRUE))
    recipient_missing <- d$annotation_status == "missing"
    after <- d
    if (recipient_missing) after$name <- label
    if (!recipient_missing && !label_present) after$name <- paste(d$name, label)
    after$annotation_status <- "provisional"
    fill <- !is.na(p$structure) & (recipient_missing | is.na(structure_values(d)))
    after[structural[fill]] <- p$structure[fill]
    if (identical(.transfer_json(after), .transfer_json(d))) next
    
    p$after <- after
    p$report$reason <- if (recipient_missing) "Replace missing name" else
      "Append to provisional annotation"
    writes[[length(writes) + 1L]] <- p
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
  for (schema in db$schemas) {
    if (!checked$snapshots[[schema]]$has_status) {
      compound_table <- table_id(schema, "ms_compound")
      execute("ALTER TABLE %s ADD COLUMN annotation_status TEXT NOT NULL DEFAULT 'missing'
               CHECK (annotation_status IN ('missing', 'provisional', 'curated'))",
              compound_table)
      old <- DBI::dbGetQuery(con, sprintf(
        "SELECT CAST(compound_id AS TEXT) AS compound_id, name FROM %s", compound_table))
      status <- .transfer_legacy_status(old$name)
      named <- status != "missing"
      if (any(named)) {
        execute("UPDATE %s SET annotation_status = ? WHERE compound_id = ?", compound_table,
                params = list(status[named], old$compound_id[named]))
      }
    }
    
    if (schema %in% recipients) .ensure_annotation_history(con, schema)
  }
  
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
      transferred_name = p$report$transferred_name,
      source_structure = p$structure,
      written_structure = p$after[transferred_fields],
      alignment = p$evidence,
      before_annotation = .transfer_json(d$current), after_annotation = .transfer_json(p$after)
    ))
    write_fields <- c("name", "annotation_status", transferred_fields)
    assignments <- paste(paste0(quote_id(write_fields), " = ?"), collapse = ", ")
    n <- execute("UPDATE %s SET %s WHERE compound_id = ? AND expid = ?",
                 table_id(d$schema, "ms_compound"), assignments,
                 params = c(unname(p$after[write_fields]), list(d$id, d$expid)))
    if (n != 1L) stop("Could not update the verified recipient ", d$id, ".")
    
    execute(
      "INSERT INTO %s (expid, compound_id, date, type, description, annotation_events)
       VALUES (?, ?, ?, 'alignment', ?, ?)
       ON CONFLICT(compound_id, date) DO UPDATE SET annotation_events =
         CASE WHEN coalesce(annotation_events, '') = '' THEN excluded.annotation_events
              ELSE annotation_events || char(10) || excluded.annotation_events END",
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
#' @title Infer annotation status from legacy names
#'
#' @description Classifies missing names as missing, names starting with an
#' exclamation mark as provisional, and other names as curated.
#'
#' @param x Stored compound names.
#' @return A character vector of annotation statuses.
#' @author Ahlam Mentag
#' @noRd
.transfer_legacy_status <- function(x) {
  ifelse(.transfer_missing_value(x), "missing",
         ifelse(startsWith(.transfer_normalize(x), "!"), "provisional", "curated"))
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
#' @description Creates or migrates the table and enforces a unique compound
#' ID and date pair. The caller manages the connection and transaction.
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
      annotation_events TEXT,
      UNIQUE(compound_id, date)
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
  
  duplicates <- DBI::dbGetQuery(con, sprintf("
    SELECT compound_id, date FROM %s
    GROUP BY compound_id, date HAVING COUNT(*) > 1 LIMIT 1", history))
  if (nrow(duplicates)) {
    stop("Cannot create UNIQUE constraint: duplicate (compound_id, date) pairs exist in annotation_history.")
  }
  DBI::dbExecute(con, sprintf("
    CREATE UNIQUE INDEX IF NOT EXISTS %s.idx_annotation_compound_date
    ON annotation_history(compound_id, date)", schema))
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
