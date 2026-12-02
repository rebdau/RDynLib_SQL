#' @title Interactively annotate a compound in an SQLite database
#'
#' @description
#' Prompts the user to construct a structured compound name and choose its
#' annotation status. After confirmation, the function saves both values
#' to the corresponding row of \code{ms_compound}.
#'
#' @details
#' This function requires an interactive R session. It displays the current
#' compound name, annotation status, and metadata before prompting for a
#' new name. The structured name incorporates annotator initials, a
#' structural confidence code (ID, AN, KA, or PU), and any applicable
#' modifiers for adducts, isotopic labeling, in-source fragments,
#' odd-electron ions, ion-neutral complexes, or molecular substructures.
#'
#' The user selects \code{"curated"} or \code{"provisional"} independently
#' of the structural confidence code. The function stores the selection
#' in \code{ms_compound.annotation_status}. The status \code{"missing"}
#' is reserved for compounds without a valid name.
#'
#' The user may also enter the formula of the detected ion, the SMILES
#' representation of the assigned neutral compound, and the mass deviation
#' in ppm. Leaving an optional field blank preserves its current value.
#'
#' If the \code{annotation_status} column is absent, the function creates
#' and initializes it before displaying the prompts. The migration can
#' therefore take effect even if the user declines confirmation.
#'
#' @param data_path \code{character(1)}. Path to the SQLite database file
#'   containing the \code{ms_compound} table.
#' @param CoMPID \code{numeric(1)}. Unique compound identifier in
#'   \code{ms_compound.compound_id}.
#'
#' @return Invisibly returns \code{TRUE} after a successful update, or
#'   \code{NULL} if the user declines confirmation. The entered annotation
#'   and metadata are saved only after confirmation.
#'
#' @author Ahlam Mentag, Rebecca Dauwe
#' @export
EnterName_SQL <- function(data_path, CoMPID) {
  if (!interactive()) {
    stop("EnterName_SQL() requires an interactive R session.")
  }
  
  # Open the database and migrate the schema if needed.
  data_con <- DBI::dbConnect(RSQLite::SQLite(), data_path)
  on.exit(DBI::dbDisconnect(data_con), add = TRUE)
  .ensure_annotation_status_SQL(data_con)
  
  # Read the compound and its current annotation status.
  cmp_data <- DBI::dbGetQuery(
    data_con,
    "
  SELECT compound_id, expid, name, annotation_status, formula,
         mass_measured, ppm_deviation, retention_time, smiles
  FROM ms_compound
  WHERE CAST(compound_id AS TEXT) = ?
  ",
    params = list(as.character(CoMPID))
  )
  
  if (nrow(cmp_data) == 0L) {
    stop("No compound found for compound_id = ", CoMPID)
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
  
  # User initials.
  rm_sel <- ""
  while (rm_sel == "") {
    rm_sel <- toupper(trimws(readline("Initials first and last name: ")))
  }
  
  if (nchar(rm_sel) != 2L) {
    stop("Initials must be exactly 2 characters.")
  }
  
  # Structural confidence.
  cat(
    "Info regarding structural confidence of the given name:\n",
    "ID = identified via NMR or spiking of standard\n",
    "AN = annotated\n",
    "KA = characterized\n",
    "PU = putative\n"
  )
  
  rm_sel1 <- ""
  while (rm_sel1 == "") {
    rm_sel1 <- toupper(trimws(readline("Structural confidence level: ")))
  }
  
  if (nchar(rm_sel1) != 2L) {
    stop("Structural confidence level must be exactly 2 characters.")
  }
  rm_sel1 <- paste0(rm_sel1, " ")
  
  # Validate the name before adding initials and modifiers.
  cat("For the following name, replace commas with underscores and primes with 'pr'.\n")
  
  repeat {
    rm_sel2 <- tolower(trimws(
      readline("Name: "),
      whitespace = "[\\h\\v]"
    ))
    
    if (!rm_sel2 %in% c("", "null", "na", "n/a") &&
        !startsWith(rm_sel2, "!")) {
      break
    }
    
    message("Enter a compound name without a leading '!'.")
  }
  rm_sel2 <- paste0(rm_sel2, " ")
  
  # Let the user choose the annotation status independently of confidence.
  repeat {
    annotation_status <- tolower(trimws(
      readline("Annotation status (curated/provisional): ")
    ))
    
    if (annotation_status %in% c("curated", "provisional")) {
      break
    }
    
    message("Please enter 'curated' or 'provisional'.")
  }
  
  # Name modifiers
  rm_sel3 <- substr(toupper(readline("Adduct (enter if none): ")), 1L, 4L)
  if (rm_sel3 != "") rm_sel3 <- paste0(rm_sel3, " ")
  
  rm_sel4 <- readline("Isotope (enter if none): ")
  if (rm_sel4 != "") rm_sel4 <- paste0(rm_sel4, " ")
  
  rm_sel5 <- readline("In-source fragment? (enter if no): ")
  if (rm_sel5 != "") rm_sel5 <- "ISF "
  
  rm_sel6 <- readline("Odd electron ion? (enter if no): ")
  if (rm_sel6 != "") rm_sel6 <- "OE "
  
  rm_sel8 <- readline("Ion-neutral complex of molecule? (enter if no): ")
  if (rm_sel8 != "") rm_sel8 <- "DIM "
  
  rm_sel9 <- readline("Ion-neutral complex? (enter if no): ")
  if (rm_sel9 != "") rm_sel9 <- "ADD "
  
  rm_sel7 <- readline("Is the name referring to part of the molecule? (y/n): ")
  
  rmsl <- paste0(
    rm_sel2, rm_sel6, rm_sel5, rm_sel3,
    rm_sel9, rm_sel8, rm_sel4, rm_sel1, rm_sel
  )
  if (tolower(rm_sel7) != "n") {
    rmsl <- paste0("[", rmsl, "]")
  }
  
  # Optional metadata.
  formul <- gsub(
    " ", "", toupper(readline("Formula (enter if none): ")),
    fixed = TRUE
  )
  smiles <- readline("SMILES (enter if none): ")
  ppm <- readline("PPM deviation (enter if none): ")
  
  cat("\nNew data to be entered:\n")
  cat("COMPNAME: ", rmsl, "\n")
  cat("ANNOTATION_STATUS: ", annotation_status, "\n")
  cat("FORMULA: ", formul, "\n")
  cat("PPM_DEVIATION: ", ppm, "\n")
  cat("SMILES: ", smiles, "\n")
  
  confirmation <- tolower(trimws(
    readline("Are you satisfied? Type 'yes' to confirm: ")
  ))
  
  if (confirmation != "yes") {
    message("Update cancelled.")
    return(invisible(NULL))
  }
  
  # Save the name and status together.
  update_fields <- c("name = :name", "annotation_status = :annotation_status")
  params <- list(
    name = rmsl,
    annotation_status = annotation_status,
    compound_id = cmp_data$compound_id
  )
  
  if (formul != "") {
    update_fields <- c(update_fields, "formula = :formula")
    params$formula <- formul
  }
  if (ppm != "") {
    update_fields <- c(update_fields, "ppm_deviation = :ppm")
    params$ppm <- ppm
  }
  if (smiles != "") {
    update_fields <- c(update_fields, "smiles = :smiles")
    params$smiles <- smiles
  }
  
  sql <- paste0(
    "UPDATE ms_compound SET ",
    paste(update_fields, collapse = ", "),
    " WHERE compound_id = :compound_id"
  )
  
  updated <- DBI::dbExecute(data_con, sql, params = params)
  if (updated == 0L) {
    stop("Compound no longer exists for compound_id = ", CoMPID)
  }
  
  message("ms_compound successfully updated for compound_id = ", CoMPID)
  invisible(TRUE)
}