#' @title Read a compound alignment
#'
#' @description Validates experiment associations supplied as a data
#'   frame or a tab-separated file and resolves the reference and
#'   target database paths.
#'
#' @param ref_db Path to the reference SQLite database.
#' @param target_db Path to the target SQLite database.
#' @param Assoc A data frame containing experiment associations or
#'   the path to a tab-separated association file.
#' @return A list of alignment rows, database paths, and supporting column
#'   names.
#' @author Ahlam Mentag
#' @noRd
.transfer_alignment <- function(ref_db, target_db, Assoc) {
  
  if (is.data.frame(Assoc)) {
    Assoc <- as.data.frame(Assoc)
  } else if (is.character(Assoc) &&
             length(Assoc) == 1L &&
             !is.na(Assoc) &&
             file.exists(Assoc)) {
    
    Assoc <- utils::read.table(
      Assoc, header = TRUE, sep = "\t",
      stringsAsFactors = FALSE,
      colClasses = "character",
      check.names = FALSE,
      na.strings = character(),
      quote = "\"", comment.char = "", fill = TRUE
    )
    
  } else {
    stop("Assoc must be a data frame or a valid association file path.")
  }
  identifiers <- c("compound_accession", "experiment_accession", "instrument", "mode")
  required <- c(paste0("ref_", identifiers), paste0("target_", identifiers))
  if (anyDuplicated(names(Assoc))) stop("Alignment column names must be unique.")
  absent <- setdiff(required, names(Assoc))
  if (length(absent)) stop("Missing alignment columns: ", paste(absent, collapse = ", "))
  
  Assoc[required] <- lapply(
    Assoc[required],
    function(x) trimws(as.character(x))
  )
  if (any(.transfer_missing_value(unlist(Assoc[required], use.names = FALSE)))) {
    stop("Alignment accessions, instruments, and modes must be present.")
  }
  
  validate_path <- function(path) {
    if (!is.character(path) || length(path) != 1L || is.na(path) ||
        !nzchar(trimws(path)) || dir.exists(path)) {
      stop("Each database path must identify a SQLite file.")
    }
    normalizePath(path, winslash = "/", mustWork = TRUE)
  }
  ref_path <- validate_path(ref_db)
  target_path <- validate_path(target_db)
  cat("Reference database :", ref_path, "\n")
  cat("Target database    :", target_path, "\n")
  list(
    rows = Assoc, ref_db = basename(ref_path), target_db = basename(target_path),
    files = unique(c(ref_path, target_path)),
    supporting = setdiff(names(Assoc), required)
  )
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
      optional <- c("annotation_type", "compound_accession", "previous_name",
                    "new_name", "previous_status", "new_status")
      optional_select <- paste(
        ifelse(optional %in% history_fields, optional, "NULL"), "AS", optional,
        collapse = ", "
      )
      rows <- fetch(table_id(schema, "annotation_history"),
                    paste("CAST(compound_id AS TEXT) AS recipient_id, annotation_id, date,",
                          "description,", legacy, "AS legacy_events,", optional_select),
                    "compound_id", ids)
      newest <- order(as.Date(rows$date, format = "%d/%m/%Y"), rows$annotation_id, decreasing = TRUE)
      for (i in newest) {
        id <- rows$recipient_id[i]
        payload <- c(rows$description[i], rows$legacy_events[i])
        lines <- unlist(strsplit(payload[!is.na(payload)], "\n", fixed = TRUE), use.names = FALSE)
        found_snapshot <- FALSE
        for (line in unique(rev(lines))) {
          event <- tryCatch(jsonlite::fromJSON(line), error = function(e) NULL)
          if (is.list(event) && identical(event$type, "alignment") &&
              is.character(event$before_annotation) && is.character(event$after_annotation)) {
            events[[id]] <- c(events[[id]], list(event))
            found_snapshot <- TRUE
          }
        }
        row <- rows[i, , drop = FALSE]
        structured_alignment <- isTRUE(row$annotation_type == "alignment_based transfer") &&
          !is.na(row$previous_status) && !is.na(row$new_status)
        if (!is.na(row$compound_accession) && !is.na(row$new_name)) {
          label <- row$new_name
          prefix <- paste0(row$previous_name, " ")
          if (!is.na(row$previous_name) && startsWith(label, prefix)) {
            label <- substring(label, nchar(prefix) + 1L)
          }
          events[[id]] <- c(events[[id]], list(list(
            recipient_compound_accession = row$compound_accession,
            new_name = row$new_name, previous_name = row$previous_name,
            new_status = row$new_status, previous_status = row$previous_status,
            structured_alignment = structured_alignment && !found_snapshot,
            transferred_name = if (structured_alignment &&
                                   !identical(row$previous_name, row$new_name)) label
          )))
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
    accessions <- c(if (schema == "main") Assoc$ref_compound_accession,
                    if (schema == target_schema) Assoc$target_compound_accession)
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
    compounds <- fetch(
      table_id(schema, "ms_compound"), compound_select, "compound_accession", accessions
    )
    if (anyDuplicated(compounds$compound_accession)) {
      stop("Duplicate compound accessions in ", schema, ".")
    }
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
    list(compounds = compounds, experiments = experiments, events = read_events(schema, compounds$compound_id))
  }
  read_source <- function(schema) {
    if (!all(c("name", "value") %in% fields(schema, "metadata"))) {
      stop("Expected a metadata table with name and value columns in ", schema, ".")
    }
    sources <- DBI::dbGetQuery(con, paste(
      "SELECT value FROM", table_id(schema, "metadata"),
      "WHERE lower(trim(name)) = 'source'"
    ))$value
    if (length(sources) != 1L || any(.transfer_missing_value(sources))) {
      stop("Expected one non-empty metadata source in ", schema, ".")
    }
    trimws(as.character(sources))
  }
  list(schemas = schemas, target_schema = target_schema, read_snapshot = read_snapshot,
       quote_id = quote_id, table_id = table_id, read_source = read_source)
}

#' @title Extract a normalized compound annotation name
#'
#' @description Extracts the compound name from a structured annotation
#'   for comparison and duplicate detection.
#'
#' @details
#' Removes alignment-based provenance wrappers, numerical annotation
#' prefixes, surrounding square brackets, and structural confidence
#' codes (ID, AN, KA, PU), including all information following them.
#'
#' The normalization is used only for comparison and does not modify
#' the original annotation stored in the database.
#'
#' @param name Character vector containing compound annotations.
#' @return A character vector of normalized compound names.
#' @author Ahlam Mentag
#' @noRd
.transfer_label_key <- function(name) {
  
  name <- .transfer_normalize(name)
  
  # Remove alignment-based provenance wrappers.
  name <- sub(
    "^!\\s+(.*?)\\s+!\\s+[^!]+\\s+!\\s+[^!]+$",
    "\\1",
    name,
    perl = TRUE
  )
  
  # Remove numerical annotation prefixes such as !11!1!
  # or !12!0.85!
  number <- paste0(
    "[+-]?(?:[0-9]+(?:[.][0-9]*)?|[.][0-9]+)",
    "(?:[eE][+-]?[0-9]+)?"
  )
  
  name <- sub(
    paste0("^![0-9]+!", number, "!\\s*"),
    "",
    name,
    perl = TRUE
  )
  
  # Remove surrounding square brackets used for partial structures.
  name <- sub(
    "^\\[(.*)\\]$",
    "\\1",
    name,
    perl = TRUE
  )
  
  # Remove the structural confidence code and everything after it.
  # Codes must occur as separate words.
  name <- sub(
    "\\s+(?:ID|AN|KA|PU)(?:\\s.*|$)",
    "",
    name,
    perl = TRUE
  )
  
  # Normalize whitespace and case.
  name <- gsub("[\\h\\v]+", " ", name, perl = TRUE)
  name <- tolower(name)
  
  .transfer_normalize(name)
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
  report_values <- function(compound, side, annotation) {
    setNames(list(compound$db, compound$expid, compound$exp$experiment_accession,
                  compound$id, compound$accession, annotation$name,
                  annotation$annotation_status), paste0(side, "_", report_fields))
  }
  # Find and verify one compound, including its current and pre-transfer annotations.
  get_compound <- function(schema, db, side, index) {
    snapshot <- snapshots[[schema]]
    cmp <- snapshot$compounds
    expected <- function(field) Assoc[[paste0(side, "_", field)]][index]
    accession <- expected("compound_accession")
    row <- match(accession, cmp$compound_accession)
    actual_expid <- cmp$expid[row]
    exp_row <- match(actual_expid, snapshot$experiments$expid)
    if (is.na(row) || is.na(exp_row)) {
      stop("Alignment row ", index, ": compound ", accession,
           " or its experiment could not be found in ", db, ".")
    }
    experiment <- as.list(snapshot$experiments[exp_row, , drop = FALSE])
    if (!isTRUE(experiment$experiment_accession == expected("experiment_accession")) ||
        !isTRUE(tolower(trimws(experiment$machine)) == tolower(expected("instrument"))) ||
        !isTRUE(tolower(trimws(experiment$mode)) == tolower(expected("mode")))) {
      stop("Alignment row ", index, ": experiment accession, instrument, or mode ",
           "does not match the database for compound ", accession, " in ", db, ".")
    }
    id <- cmp$compound_id[row]
    current <- as.list(cmp[row, c("name", "annotation_status", structural), drop = FALSE])
    original <- current
    # Recover the local annotation before earlier transfers.
    events <- if (current$annotation_status == "provisional") snapshot$events[[id]]
    for (event in events) {
      if (isTRUE(event$structured_alignment)) {
        if (!identical(event$new_name, original$name) ||
            !identical(event$new_status, original$annotation_status)) break
        original$name <- event$previous_name
        original$annotation_status <- event$previous_status
        # The structured history records previous names and statuses only.
        original[structural] <- rep(list(NA), length(structural))
        next
      }
      if (is.null(event$after_annotation)) next
      if (!identical(event$after_annotation, .transfer_json(original))) break
      original <- jsonlite::fromJSON(event$before_annotation)
      original <- lapply(original, function(value) if (is.null(value)) NA else value)
    }
    list(schema = schema, db = db, id = id, expid = actual_expid,
         exp = experiment, accession = accession, current = current, original = original)
  }
  # Normalize the structural fields for comparison.
  structure_values <- function(x) vapply(x[structural], .transfer_normalize, character(1))
  conflicts <- ambiguous <- proposals <- writes <- list()
  counts <- setNames(integer(length(category_names)), category_names)
  
  other_side <- c(ref = "target", target = "ref")
  for (i in seq_len(nrow(Assoc))) {
    ref <- get_compound("main", alignment$ref_db, "ref", i)
    target <- get_compound(db$target_schema, alignment$target_db, "target", i)
    if (ref$schema == target$schema && ref$id == target$id) next
    
    pair <- list(ref = ref, target = target)
    for (side in names(pair)) {
      src <- pair[[side]]
      dest <- pair[[other_side[[side]]]]
      s <- src$original
      d <- dest$current
      source_status <- s$annotation_status
      recipient_status <- d$annotation_status
      category <- if (source_status == "missing") "missing_source" else
        paste(source_status, "to", recipient_status, sep = "_")
      counts[category] <- counts[category] + 1L
      if (source_status == "missing") next
      
      report <- c(report_values(src, "source", s), report_values(dest, "recipient", d),
                  list(transferred_name = NA_character_, reason = ""))
      source_name <- .transfer_label_key(s$name)
      source_structure <- structure_values(s)
      different <- structural[which(source_structure != structure_values(d))]
      if (recipient_status == "curated") {
        reasons <- c(
          if (!identical(source_name, .transfer_label_key(d$name))) "Different curated names",
          if (length(different)) paste("Different", different)
        )
        if (source_status == "curated" && length(reasons)) {
          report$reason <- paste(reasons, collapse = "; ")
          conflicts[[length(conflicts) + 1L]] <- report
        }
        next
      }
      
      provenance <- unlist(src$exp[c("machine", "mode", "experiment_accession")])
      if (any(.transfer_missing_value(c(provenance, src$accession, dest$accession, dest$exp$experiment_accession)))) {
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
  
  source_names <- list()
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
      ambiguous <- c(ambiguous, lapply(reports, function(report) {
        if (!nzchar(report$reason)) report$reason <- "Competing source annotations"
        report
      }))
      next
    }
    
    recipient <- group[[1L]]$dest
    history <- snapshots[[recipient$schema]]$events[[recipient$id]]
    current <- recipient$current
    label_key <- labels[[1L]]
    # Recognize labels retained in older, concatenated provisional names.
    name_present <- label_key %in% .transfer_label_key(current$name) ||
      any(vapply(history, function(event) {
        label <- event$transferred_name
        if (is.null(label) || is.na(current$name)) return(FALSE)
        key <- if (is.null(event$annotation_label)) {
          .transfer_label_key(label)
        } else event$annotation_label
        identical(key, label_key) &&
          (endsWith(paste0(" ", current$name), paste0(" ", label)) ||
             grepl(paste0(" ", label, " ! "), paste0(" ", current$name), fixed = TRUE))
      }, logical(1)))
    # Retrieve previously recorded annotation names for this compound.
    recorded_names <- unlist(
      lapply(
        Filter(function(event) {
          identical(
            event$recipient_compound_accession,
            recipient$accession
          )
        }, history),
        `[[`,
        "new_name"
      ),
      use.names = FALSE
    )
    
    # Normalize historical annotation names for duplicate checking.
    recorded_names <- unique(
      .transfer_label_key(recorded_names)
    )
    
    # Remove missing annotation names.
    recorded_names <- recorded_names[!is.na(recorded_names)]
    
    donors <- vapply(group, function(p) p$src$accession, character(1))
    for (donor in sort(unique(donors), method = "radix")) {
      same_source <- group[donors == donor]
      p <- same_source[[1L]]
      p$evidence <- unname(unique(lapply(same_source, `[[`, "evidence")))
      p$dest$current <- current
      after <- current
      reason <- "Record corroborating evidence"
      missing_name <- current$annotation_status == "missing"
      
      if (missing_name || !name_present) {
        after$name <- p$report$transferred_name
        reason <- if (missing_name) "Replace missing name" else "Replace provisional annotation"
      }
      # Compare the actual compound name with historical annotations,
      # independently of annotation prefixes and provenance.
      annotation_key <- .transfer_label_key(p$src$original$name)
      
      if (!is.na(annotation_key) &&
          annotation_key %in% recorded_names) {
        next
      }
      name_present <- TRUE
      
      donor_schema <- p$src$schema
      if (is.null(source_names[[donor_schema]])) {
        source_names[[donor_schema]] <- db$read_source(donor_schema)
      }
      p$source_database <- source_names[[donor_schema]]
      
      after$annotation_status <- "provisional"
      fill <- !is.na(p$structure) & (missing_name | is.na(structure_values(current)))
      after[structural[fill]] <- p$structure[fill]
      if (identical(reason, "Record corroborating evidence") &&
          !identical(.transfer_json(after), .transfer_json(current))) {
        reason <- "Fill missing structure and record corroborating evidence"
      }
      p$after <- after
      p$report$reason <- reason
      writes[[length(writes) + 1L]] <- p
      current <- after
      recorded_names <- unique(
        c(recorded_names, annotation_key)
      )
    }
  }
  
  report_columns <- c(paste0("source_", report_fields), paste0("recipient_", report_fields),
                      "transferred_name", "reason")
  empty_report <- as.data.frame(setNames(rep(list(character()), length(report_columns)),
                                         report_columns))
  reports <- list(transfers = lapply(writes, `[[`, "report"), conflicts = conflicts,
                  ambiguous = ambiguous)
  tables <- lapply(reports, function(rows) {
    if (!length(rows)) return(empty_report)
    do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  })
  result <- c(list(counts = data.frame(category = names(counts), n = unname(counts))), tables)
  list(result = result, writes = writes, snapshots = snapshots)
}


#' @title Write a checked annotation transfer plan
#'
#' @description Updates recipients and records structured alignment history.
#' The caller manages the transaction.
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
    if (!identical(.transfer_json(p$after), .transfer_json(d$current))) {
      write_fields <- c("name", "annotation_status", transferred_fields)
      assignments <- paste(paste0(quote_id(write_fields), " = ?"), collapse = ", ")
      n <- execute("UPDATE %s SET %s WHERE compound_id = ? AND expid = ?",
                   table_id(d$schema, "ms_compound"), assignments,
                   params = c(unname(p$after[write_fields]), list(d$id, d$expid)))
      if (n != 1L) stop("Could not update the verified recipient ", d$id, ".")
    }
    
    execute(
      "INSERT INTO %s (
         expid, compound_id, compound_accession, date, author,
         annotation_type, previous_name, new_name, previous_status, new_status,
         source_database, source_experiment_accession, source_compound_accession,
         description, \"references\"
       ) VALUES (
         ?, ?, ?, ?, NULL,
         'alignment_based transfer', ?, ?, ?, ?, ?, ?, ?, NULL, NULL
       )",
      table_id(d$schema, "annotation_history"),
      params = list(
        d$expid, d$id, d$accession, date,
        d$current$name, p$after$name,
        d$current$annotation_status, p$after$annotation_status,
        p$source_database, s$exp$experiment_accession, s$accession
      )
    )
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
    )', history))
  
  columns <- DBI::dbGetQuery(
    con, sprintf("PRAGMA %s.table_info(annotation_history)", schema)
  )$name
  
  
  if (!"references" %in% columns && "reference" %in% columns) {
    DBI::dbExecute(
      con, paste('ALTER TABLE', history, 'RENAME COLUMN "reference" TO "references"')
    )
    columns[columns == "reference"] <- "references"
  }
  
  added <- setdiff(c(
    "compound_accession", "author", "annotation_type",
    "previous_name", "new_name", "previous_status", "new_status",
    "source_database", "source_experiment_accession",
    "source_compound_accession", "references"
  ), columns)
  
  for (column in added) {
    DBI::dbExecute(con, paste(
      "ALTER TABLE", history, "ADD COLUMN",
      DBI::dbQuoteIdentifier(con, column), "TEXT"
    ))
  }
  
  if ("compound_accession" %in% added) {
    DBI::dbExecute(con, sprintf("
      UPDATE %s AS h
      SET compound_accession = (
        SELECT max(c.compound_accession)
        FROM %s.ms_compound AS c
        WHERE c.compound_id = h.compound_id
          AND (h.expid IS NULL OR c.expid = h.expid)
        HAVING count(*) = 1
      )
    ", history, schema))
  }
  
  if ("annotation_type" %in% added && "type" %in% columns) {
    DBI::dbExecute(con, sprintf("
      UPDATE %s
      SET annotation_type =
        CASE WHEN type = 'alignment' THEN 'alignment_based transfer' ELSE type END
    ", history))
  }
  
  invisible(NULL)
}

#' @title Upgrade annotation history in an existing database
#' @param con Open writable DBI SQLite connection.
#' @return Invisibly returns the names of the resulting columns.
#' @export
update_annotation_history_SQL <- function(con) {
  DBI::dbWithTransaction(con, {
    .ensure_annotation_history(con)
    invisible(DBI::dbListFields(con, "annotation_history"))
  })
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
