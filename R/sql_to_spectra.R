#' @title convert an sql database to a spectra object 
#'
#' @param sql_path the path to the sql database
#' 
#' @return a spectra object of the sql database
#' 
#' @import DBI
#' @import RSQLite
#' @import CompoundDb
#' 
#' @author Ahlam Mentag
#' 
#' @export
sql_to_spectra <- function(sql_path) {
  path <- normalizePath(sql_path, mustWork = TRUE)
  cdb <- CompoundDb::CompDb(path, flags = RSQLite::SQLITE_RO)
  con <- CompoundDb::dbconn(cdb)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  sp <- Spectra::Spectra(cdb)
  
  # Read the standard Spectra fields through CompoundDb to retain
  # its variable names and type conversions.
  standard_columns <- c(
    "spectrum_id", "msLevel", "rtime", "acquisitionNum", "scanIndex",
    "dataOrigin", "centroided", "smoothed", "polarity", "precScanNum",
    "precursorMz", "precursorIntensity", "precursorCharge",
    "collisionEnergy", "isolationWindowLowerLimit",
    "isolationWindowLowerMz", "isolationWindowTargetMz",
    "isolationWindowUpperLimit", "isolationWindowUpperMz"
  )
  columns <- intersect(standard_columns, Spectra::spectraVariables(sp))
  
  if (!"spectrum_id" %in% columns) {
    stop("The backend did not expose spectrum_id.", call. = FALSE)
  }
  
  sd <- Spectra::spectraData(sp, columns = columns)
  
  for (column in intersect(c("centroided", "smoothed"), names(sd))) {
    sd[[column]] <- as.logical(sd[[column]])
  }
  
  # Match database rows explicitly to preserve the order of the spectra.
  match_rows <- function(ids, rows, key, table) {
    keys <- as.character(rows[[key]])
    if (anyDuplicated(keys[!is.na(keys)])) {
      stop(table, ".", key, " contains duplicate IDs.", call. = FALSE)
    }
    match(as.character(ids), keys, incomparables = NA_character_)
  }
  
  add_columns <- function(sd, rows, idx, table, skip = character()) {
    for (column in setdiff(names(rows), skip)) {
      output_name <- column
      if (output_name %in% names(sd)) {
        output_name <- paste(table, column, sep = "_")
        output_name <- tail(make.unique(c(names(sd), output_name)), 1L)
      }
      sd[[output_name]] <- rows[[column]][idx]
    }
    sd
  }
  
  spectra <- DBI::dbReadTable(con, "msms_spectrum")
  spectrum_idx <- match_rows(
    sd$spectrum_id, spectra, "spectrum_id", "msms_spectrum"
  )
  if (anyNA(spectrum_idx)) {
    stop("Could not match all spectra to their database IDs.", call. = FALSE)
  }
  sd <- add_columns(sd, spectra, spectrum_idx, "msms_spectrum", skip = columns)
  
  compounds <- DBI::dbReadTable(con, "ms_compound")
  compound_ids <- spectra$compound_id[spectrum_idx]
  compound_idx <- match_rows(
    compound_ids, compounds, "compound_id", "ms_compound"
  )
  sd <- add_columns(sd, compounds, compound_idx, "ms_compound",
                    skip = "compound_id")
  
  if (DBI::dbExistsTable(con, "experiment") && "expid" %in% names(compounds)) {
    experiments <- DBI::dbReadTable(con, "experiment")
    experiment_idx <- match_rows(
      compounds$expid[compound_idx], experiments, "expid", "experiment"
    )
    sd <- add_columns(sd, experiments, experiment_idx, "experiment",
                      skip = "expid")
  }
  
  # Store related records in list columns when a compound can have several.
  available_tables <- DBI::dbListTables(con)
  for (table in intersect(c("annotation_history", "Synonym", "synonym",
                            "cspp", "gnps"), available_tables)) {
    if (!"compound_id" %in% DBI::dbListFields(con, table)) next
    
    rows <- DBI::dbReadTable(con, table)
    row_groups <- split(seq_len(nrow(rows)), as.character(rows$compound_id))
    groups_by_spectrum <- unname(row_groups[as.character(compound_ids)])
    
    for (column in setdiff(names(rows), "compound_id")) {
      output_name <- column
      if (output_name %in% names(sd)) {
        output_name <- paste(table, column, sep = "_")
        output_name <- tail(make.unique(c(names(sd), output_name)), 1L)
      }
      
      values <- rows[[column]]
      sd[[output_name]] <- lapply(groups_by_spectrum, function(idx) {
        values[idx]
      })
    }
  }
  
  peaks <- Spectra::peaksData(sp)
  sd$mz <- IRanges::NumericList(lapply(peaks, function(p) p[, "mz"]))
  sd$intensity <- IRanges::NumericList(
    lapply(peaks, function(p) p[, "intensity"])
  )
  
  Spectra::Spectra(sd)
}