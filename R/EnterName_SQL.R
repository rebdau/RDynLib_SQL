#' @title Interactively annotate a compound in an SQLite database
#'
#' @description
#' Prompts for a structured compound name and annotation status. On
#' confirmation, updates `ms_compound` and records the manual annotation
#' in `annotation_history` in the same transaction.
#'
#' @details
#' The structured name includes the annotator's initials, structural
#' confidence code, and any applicable ion or substructure modifiers.
#' Annotation status is selected independently as `"curated"` or
#' `"provisional"`. Blank formula, SMILES, and ppm fields keep their current
#' values. The optional history author, description, and references are
#' stored as SQL NULL when blank.
#'
#' The history keeps the first event for each combination of compound
#' accession, new name, and annotation type. For compounds with no
#' accession, the local compound ID identifies the compound. A repeat
#' annotation can update the compound without inserting a second event.
#' The `annotation_status` schema migration runs before the prompts if needed.
#' The new entered annotation is then stored in the annotation_history table as 
#' a manual annotation type if it was not already added.
#'
#' @param data_path Character scalar. Path to the SQLite database.
#' @param CoMPID Numeric or character scalar. Unique local compound identifier.
#' @return Invisibly returns `TRUE` after saving or `NULL` if cancelled.
#' @author Ahlam Mentag, Rebecca Dauwe
#' @export
EnterName_SQL <- function(data_path, CoMPID) {
  if (!interactive()) {
    stop("EnterName_SQL() requires an interactive R session.")
  }
  
  data_con <- DBI::dbConnect(RSQLite::SQLite(), data_path)
  on.exit(DBI::dbDisconnect(data_con), add = TRUE)
  .ensure_annotation_status_SQL(data_con)
  
  # Older databases can lack the accession column.
  accession_expr <- if ("compound_accession" %in%
                        DBI::dbListFields(data_con, "ms_compound")) {
    "compound_accession"
  } else {
    "NULL AS compound_accession"
  }
  cmp_data <- DBI::dbGetQuery(data_con, paste0("
    SELECT compound_id, ", accession_expr, ", expid, name,
           annotation_status, formula, mass_measured, ppm_deviation,
           retention_time, smiles
    FROM ms_compound
    WHERE CAST(compound_id AS TEXT) = ?
  "), params = list(as.character(CoMPID)))
  
  if (nrow(cmp_data) == 0L) {
    stop("No compound found for compound_id = ", CoMPID)
  }
  if (nrow(cmp_data) != 1L) {
    stop("More than one compound found for compound_id = ", CoMPID)
  }
  
  cat("Currently, this info for your compound is present:\n")
  cat("COMPID: ", cmp_data$compound_id, "\n")
  cat("COMPNAME: ", cmp_data$name, "\n")
  cat("ANNOTATION_STATUS: ", cmp_data$annotation_status, "\n")
  cat("FORMULA: ", cmp_data$formula, "\n")
  cat("MASS_MEASURED: ", cmp_data$mass_measured, "\n")
  cat("PPM_DEVIATION: ", cmp_data$ppm_deviation, "\n")
  cat("RETENTION_TIME: ", cmp_data$retention_time, "\n")
  cat("EXPID: ", cmp_data$expid, "\n")
  cat("SMILES: ", cmp_data$smiles, "\n\n")
  
  initials <- ""
  while (initials == "") {
    initials <- toupper(trimws(readline("Initials first and last name: ")))
  }
  if (nchar(initials) != 2L) {
    stop("Initials must be exactly 2 characters.")
  }
  
  cat(
    "Info regarding structural confidence of the given name:\n",
    "ID = identified via NMR or spiking of standard\n",
    "AN = annotated\n",
    "KA = characterized\n",
    "PU = putative\n"
  )
  confidence <- ""
  while (confidence == "") {
    confidence <- toupper(trimws(readline("Structural confidence level: ")))
  }
  if (nchar(confidence) != 2L) {
    stop("Structural confidence level must be exactly 2 characters.")
  }
  
  cat("For the following name, replace commas with underscores and primes with 'pr'.\n")
  repeat {
    compound_name <- tolower(trimws(readline("Name: "), whitespace = "[\\h\\v]"))
    if (!compound_name %in% c("", "null", "na", "n/a") &&
        !startsWith(compound_name, "!")) break
    message("Enter a compound name without a leading '!'.")
  }
  
  repeat {
    annotation_status <- tolower(trimws(
      readline("Annotation status (curated/provisional): ")
    ))
    if (annotation_status %in% c("curated", "provisional")) break
    message("Please enter 'curated' or 'provisional'.")
  }
  
  adduct <- substr(toupper(readline("Adduct (enter if none): ")), 1L, 4L)
  isotope <- readline("Isotope (enter if none): ")
  isf <- readline("In-source fragment? (enter if no): ")
  oe <- readline("Odd electron ion? (enter if no): ")
  dim <- readline("Ion-neutral complex of molecule? (enter if no): ")
  add <- readline("Ion-neutral complex? (enter if no): ")
  part <- readline("Is the name referring to part of the molecule? (y/n): ")
  
  name_parts <- c(
    compound_name,
    if (oe != "") "OE",
    if (isf != "") "ISF",
    if (adduct != "") adduct,
    if (add != "") "ADD",
    if (dim != "") "DIM",
    if (isotope != "") isotope,
    confidence, initials
  )
  new_name <- paste(name_parts, collapse = " ")
  if (tolower(part) != "n") {
    new_name <- paste0("[", new_name, "]")
  }
  
  formula <- gsub(" ", "", toupper(readline("Formula (enter if none): ")), fixed = TRUE)
  smiles <- readline("SMILES (enter if none): ")
  ppm <- readline("PPM deviation (enter if none): ")
  
  read_optional <- function(prompt) {
    value <- trimws(readline(prompt))
    if (nzchar(value)) value else NA_character_
  }
  author <- read_optional("History author (optional): ")
  description <- read_optional("History description (optional): ")
  references <- read_optional("History references (optional): ")
  
  cat("\nNew data to be entered:\n")
  cat("COMPNAME: ", new_name, "\n")
  cat("ANNOTATION_STATUS: ", annotation_status, "\n")
  cat("FORMULA: ", formula, "\n")
  cat("PPM_DEVIATION: ", ppm, "\n")
  cat("SMILES: ", smiles, "\n")
  cat("HISTORY AUTHOR: ", author, "\n")
  cat("HISTORY DESCRIPTION: ", description, "\n")
  cat("HISTORY REFERENCES: ", references, "\n")
  confirmation <- tolower(trimws(
    readline("Are you satisfied? Type 'yes' to confirm: ")
  ))
  if (confirmation != "yes") {
    message("Update cancelled.")
    return(invisible(NULL))
  }
  
  update_fields <- c("name = :name", "annotation_status = :annotation_status")
  params <- list(
    name = new_name, annotation_status = annotation_status,
    compound_id = cmp_data$compound_id,
    previous_name = cmp_data$name, previous_status = cmp_data$annotation_status
  )
  optional_metadata <- c(formula = formula, ppm_deviation = ppm, smiles = smiles)
  for (field in names(optional_metadata)[nzchar(optional_metadata)]) {
    update_fields <- c(update_fields, paste0(field, " = :", field))
    params[[field]] <- optional_metadata[[field]]
  }
  
  accession <- trimws(as.character(cmp_data$compound_accession))
  if (toupper(accession) %in% c("", "NULL", "NA", "N/A")) {
    accession <- NA_character_
  }
  history_inserted <- DBI::dbWithTransaction(data_con, {
    DBI::dbExecute(data_con, '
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
    
    updated <- DBI::dbExecute(data_con, paste0(
      "UPDATE ms_compound SET ", paste(update_fields, collapse = ", "),
      " WHERE compound_id = :compound_id",
      " AND name IS :previous_name AND annotation_status IS :previous_status"
    ), params = params)
    if (updated != 1L) {
      stop("Compound changed or disappeared before confirmation: ", CoMPID)
    }
    
    DBI::dbExecute(data_con, "
      INSERT INTO annotation_history (
        expid, compound_id, compound_accession, date, author,
        annotation_type, previous_name, new_name, previous_status, new_status,
        description, \"references\"
      )
      SELECT :expid, :compound_id, :accession, :date, :author,
             :annotation_type, :previous_name, :new_name, :previous_status,
             :new_status, :description, :references
      WHERE NOT EXISTS (
        SELECT 1 FROM annotation_history
        WHERE annotation_type = :annotation_type
          AND new_name = :new_name
          AND (
            compound_accession = :accession
            OR (:accession IS NULL AND compound_id = :compound_id
                AND (compound_accession IS NULL
                     OR UPPER(TRIM(compound_accession)) IN ('', 'NULL', 'NA', 'N/A')))
          )
      )
    ", params = list(
      expid = cmp_data$expid, compound_id = cmp_data$compound_id,
      accession = accession, date = format(Sys.Date(), "%d/%m/%Y"),
      author = author, annotation_type = "manual annotation",
      previous_name = cmp_data$name, new_name = new_name,
      previous_status = cmp_data$annotation_status, new_status = annotation_status,
      description = description, references = references
    ))
  })
  
  message("ms_compound successfully updated for compound_id = ", CoMPID)
  if (history_inserted == 0L) {
    message("This manual annotation is already recorded in annotation_history.")
  }
  invisible(TRUE)
}
