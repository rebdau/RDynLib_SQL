#' @title Compute CSPP scores for one experiment and update the compound_add SQL
#'        table
#'
#' @description 
#' cspp.tot_SQL() computes CSPP (Conversion-Specific Product Pair) scores for all
#' compounds belonging to a given experiment and updates the corresponding rows
#' in the \code{compound_add} table of a SQLite database.
#'
#' @details 
#' For each compound in the experiment, theoretical conversion products are
#' generated based on the conversion definitions provided in a CSPP configuration
#' file. Candidate precursor/product pairs are matched using mass differences
#' and retention time constraints, and their MS/MS spectra are compared to
#' compute similarity scores.
#'
#' No rows representing the different compound IDs of the experiment need to be
#' pre-created in the \code{compound_add} table. During execution, CSPP scores
#' are written to the columns specified in the CSPP configuration file. If no
#' valid conversions are found for a given compound, the corresponding CSPP
#' fields are left as \code{NA}.
#'
#' @param sql_path `Character(1)` string giving the path to the SQLite database.
#'
#' @param expid `Integer(1)` experiment id. Only compounds belonging to this
#'   experiment are processed.
#'
#' @param mzerr `Numeric(1)` mass tolerance (in Da) used to match precursor and
#'   product ions. Default it is configured for ftms data
#'   \code{0.01}, for qtof data the user could set it to \code{0.015}.
#'   
#' @param spectrum_type `Character(1)` string giving the spectrum type to use,
#'  if NULL then the parameter is not taking into account.
#'
#' @param cspp `Character(1)` string giving the path to the CSPP configuration 
#'   file. This file defines the conversion types, mass differences,
#'   elution order, and the target columns in \code{compound_add}.
#'
#' @param peakwidth `Numeric(1)` retention time window used to enforce elution 
#'   order constraints between substrate and product compounds. If \code{NULL},
#'   defaults to \code{0.2}.
#'
#' @param IntThres Numeric intensity threshold applied to MS/MS fragment ions
#'   before similarity calculations. Default it is configured for ftms data
#'   \code{100}, for qtof data the user could set it to \code{5}.
#'   
#' @param charge_file `Character(1)` or `NULL`. Path to an optional Excel file
#'   containing at least the columns \code{compound_id} and \code{doublecharged}
#'   (boolean: TRUE for doubly charged ions, FALSE for singly charged ions).
#'   Unlisted compounds are assumed to be singly charged. 
#'   For compounds annotated as doubly charged, the measured m/z is converted
#'   to the equivalent singly charged ion m/z before calculating mass
#'   differences for CSPP annotation. The correction accounts for the
#'   experiment ionization mode, assuming protonated or deprotonated
#'   molecular ions.
#'   
#' @return Invisibly returns the updated \code{compound_add} data frame
#'   corresponding to the processed experiment. The primary effect of the
#'   function is the update of the SQL table.
#'
#' @import DBI
#' @import RSQLite
#' @import data.table
#' 
#' @author Ahlam Mentag
#' 
#' @export
calculate_CSPP_SQL <- function(sql_path, expid,
                         mzerr = 0.01,
                         cspp = "cspp.txt",
                         peakwidth = 0.2,
                         IntThres = 0,
                         mz_tol = 0.3,
                         dot_thresh = 0,
                         min_common = 0,
                         spectrum_type = NULL,
                         charge_file = NULL,
                         reset = TRUE,
                         verbose = TRUE) {
  log <- function(...) {
    if (verbose) {
      message(sprintf(...))
    }
  }
  
  con <- DBI::dbConnect(RSQLite::SQLite(), sql_path)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  inp.x <- data.table::as.data.table(DBI::dbGetQuery(
    con,
    "SELECT compound_id, mass_measured, retention_time
     FROM ms_compound
     WHERE expid = ?",
    params = list(expid)
  ))
  
  experiment_ids <- as.character(inp.x$compound_id)
  inp.x <- inp.x[!is.na(mass_measured)]
  inp.x[, compound_id := as.character(compound_id)]
  
  log("Loaded MS1 compounds: %d", nrow(inp.x))
  
  # Optional charge correction
  if (!is.null(charge_file)) {
    
    # Retrieve experiment ionization mode
   mode <- DBI::dbGetQuery(
  con,
  "SELECT mode FROM experiment WHERE expid = ?",
  params = list(as.character(expid))
)$mode
    
    # Validate ionization mode
    if (length(mode) != 1L || !mode %in% c("pos", "neg")) {
      stop("Missing or invalid experiment ionization mode.")
    }
    
    # Determine mass correction according to ionization mode
    correction <- if (mode == "neg") 1.007276 else -1.007276
    
    # Import charge annotations
    charge_dt <- data.table::as.data.table(
      readxl::read_excel(charge_file)
    )
    
    # Check required columns
    if (!all(c("compound_id", "doublecharged") %in% names(charge_dt))) {
      stop("charge_file must contain compound_id and doublecharged columns.")
    }
    
    charge_dt[, compound_id := as.character(compound_id)]
    charge_dt[, doublecharged :=
                tolower(trimws(as.character(doublecharged)))
    ]
    
    # Identify doubly charged compounds
    double_ids <- charge_dt[
      doublecharged %in% c("true", "t", "1"),
      compound_id
    ]
    
    # Convert to equivalent singly charged ion m/z
    inp.x[
      compound_id %in% double_ids,
      mass_measured := 2 * mass_measured + correction
    ]
    
    log(
      "Charge correction applied to %d compounds (%s mode).",
      sum(inp.x$compound_id %in% double_ids),
      mode
    )
  }
  
  mz_by_id <- setNames(inp.x$mass_measured, inp.x$compound_id)
  
  conv_raw <- data.table::fread(cspp)
  conv <- data.table::data.table(
    type = trimws(conv_raw[[1L]]),
    mzdiff = as.numeric(conv_raw[[3L]]),
    direc = as.integer(conv_raw[[5L]])
  )
  conv[, col_name := type]
  
  spectrum_sql <- "
    SELECT s.spectrum_id, s.compound_id, s.precursor_mz
    FROM msms_spectrum s
    JOIN ms_compound c ON c.compound_id = s.compound_id
    WHERE c.expid = ? AND s.ms_level = 2
  "
  spectrum_params <- list(expid)
  
  if (is.null(spectrum_type)) {
    log("Spectrum type: all MS2 spectrum types")
  } else {
    placeholders <- paste(rep("?", length(spectrum_type)), collapse = ", ")
    spectrum_sql <- paste0(
      spectrum_sql, " AND s.spectrum_type IN (", placeholders, ")"
    )
    spectrum_params <- c(spectrum_params, as.list(spectrum_type))
    log("Spectrum type: %s", paste(spectrum_type, collapse = ", "))
  }
  
  spec_df <- data.table::as.data.table(DBI::dbGetQuery(
    con, spectrum_sql, params = spectrum_params
  ))
  
  peak_df <- data.table::as.data.table(DBI::dbGetQuery(
    con,
    "SELECT p.spectrum_id, p.mz, p.intensity, s.compound_id
     FROM msms_spectrum_peak p
     JOIN msms_spectrum s ON s.spectrum_id = p.spectrum_id
     JOIN ms_compound c ON c.compound_id = s.compound_id
     WHERE c.expid = ? AND p.intensity >= ?",
    params = list(expid, IntThres)
  ))
  
  ms2_df <- peak_df[spec_df, on = "spectrum_id", nomatch = 0]
  ms2_list <- split(ms2_df, ms2_df$compound_id)
  
  log("Loaded MS2 compounds: %d", length(ms2_list))
  if (length(ms2_list) == 0L) {
    stop("No MS2 spectra retrieved. Check expid and spectrum_type.")
  }
  cspp_cols <- unique(conv$col_name)
  
  if (!DBI::dbExistsTable(con, "compound_add")) {
    log("Creating compound_add table.")
    
    comp_add <- data.table::data.table(
      compound_id = unique(inp.x$compound_id),
      GNPS = NA_character_[seq_along(unique(inp.x$compound_id))]
    )
    
    for (col in cspp_cols) {
      comp_add[, (col) := NA_character_]
    }
  } else {
    comp_add <- data.table::as.data.table(
      DBI::dbReadTable(con, "compound_add")
    )
    comp_add[, compound_id := as.character(compound_id)]
    
    missing_ids <- setdiff(inp.x$compound_id, comp_add$compound_id)
    if (length(missing_ids) > 0L) {
      log("Adding %d missing compound_ids to compound_add", length(missing_ids))
      comp_add <- data.table::rbindlist(
        list(comp_add, data.table::data.table(compound_id = missing_ids)),
        use.names = TRUE,
        fill = TRUE
      )
    }
    
    missing_cols <- setdiff(cspp_cols, names(comp_add))
    if (length(missing_cols) > 0L) {
      log("Adding missing columns to compound_add: %s",
          paste(missing_cols, collapse = ", "))
      comp_add[, (missing_cols) := NA_character_]
    }
  }
  
  if (reset) {
    for (col in cspp_cols) {
      comp_add[compound_id %in% experiment_ids, (col) := NA_character_]
    }
  }
  
  success <- character()
  product_id <- function(entries) sub("^.*!!", "", entries)
  
  for (k in seq_len(nrow(conv))) {
    log("Conversion %d/%d (%s)", k, nrow(conv), conv$type[k])
    
    res <- score_CSPP_conversion(
      inp.x,
      mzdiff = conv$mzdiff[k],
      direc = conv$direc[k],
      peakwidth = peakwidth,
      mzerr = mzerr,
      ms2_split = ms2_list,
      IntThres = IntThres,
      mz_tol = mz_tol,
      dot_thresh = dot_thresh,
      min_common = min_common
    )
    
    if (is.null(res) || nrow(res) == 0L) {
      next
    }
    
    res <- unique(
      data.table::as.data.table(res),
      by = c("COMPID.sub", "COMPID.prod")
    )
    
    res[, mz_diff := round(abs(
      unname(mz_by_id[as.character(COMPID.prod)]) -
        unname(mz_by_id[as.character(COMPID.sub)])
    ), 2)]
    
    res[, val := paste0(
      "!!", COMMON_IONS,
      "!", round((FORW_IONS + REV_IONS) / 2, 3),
      "!", round((DOT_IONS + DOT_LOSS) / 2, 3),
      "!", DOT_IONS,
      "!", DOT_LOSS,
      "!", FORW_IONS,
      "!", REV_IONS,
      "!", FORW_LOSS,
      "!", REV_LOSS,
      "!", mz_diff,
      "!!", COMPID.prod
    )]
    
    res_agg <- res[
      , .(val = paste(unique(val), collapse = "|")),
      by = .(sub_id = as.character(COMPID.sub))
    ]
    
    col <- conv$col_name[k]
    
    comp_add[
      res_agg,
      on = .(compound_id = sub_id),
      (col) := {
        old <- get(col)
        incoming <- i.val
        
        vapply(seq_along(incoming), function(i) {
          if (is.na(old[i]) || !nzchar(old[i])) {
            return(incoming[i])
          }
          
          old_entries <- strsplit(old[i], "|", fixed = TRUE)[[1L]]
          new_entries <- strsplit(incoming[i], "|", fixed = TRUE)[[1L]]
          keep <- !product_id(old_entries) %in% product_id(new_entries)
          
          paste(c(old_entries[keep], new_entries), collapse = "|")
        }, character(1))
      }
    ]
    
    success <- c(success, col)
  }
  
  DBI::dbWithTransaction(con, {
    DBI::dbWriteTable(con, "compound_add", comp_add, overwrite = TRUE)
  })
  
  log(
    "Successful conversions: %s",
    if (length(success) == 0L) "none" else paste(unique(success), collapse = ", ")
  )
  
  invisible(comp_add)
}