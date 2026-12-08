#' Align two LC-MS experiments within a DynLib database
#'
#' Aligns compounds from two LC-MS experiments stored in the same
#' DynLib SQLite database and acquired in the same ionization mode.
#' Compound associations are established using precursor masses,
#' retention times and MS2 spectral similarity.
#'
#' @details
#' The alignment procedure consists of five main steps:
#'
#' 1. Initial local alignment based on precursor mass agreement
#'    and local retention-time differences.
#' 2. Spectral filtering of candidate compound pairs based on
#'    the proportion of matched reference fragment ions and
#'    the cosine similarity of matched fragment intensities.
#' 3. Removal of retention-time outliers.
#' 4. Robust piecewise linear regression to model retention-time
#'    differences between experiments.
#' 5. Final compound association based on precursor mass agreement,
#'    predicted retention time and MS2 spectral similarity.
#'
#' Both experiments must have the same ionization mode.
#' No precursor or fragment mass shift is applied.
#'
#' Only fragment ions satisfying the minimum intensity threshold
#' are considered for spectral comparison. The matching ratio
#' corresponds to the fraction of reference fragment ions matched
#' in the target spectrum. Cosine similarity is calculated using
#' the intensities of matched fragment ions only. At least two
#' matched fragment ions are required.
#'
#' The same spectral matching criteria are applied before
#' retention-time regression and during final compound association.
#'
#' When several target candidates satisfy all matching criteria,
#' candidates are ranked by increasing retention-time prediction
#' error, decreasing cosine similarity, decreasing fragment
#' matching ratio and increasing precursor mass error.
#'
#' At most one target compound is selected per reference compound
#' during each alignment run. However, several reference compounds
#' may be associated with the same target compound.
#'
#' Associations are stored using persistent compound and experiment
#' accessions rather than database-specific identifiers.
#' Existing associations are preserved and identical association
#' keys are not added again. Repeated alignment with different
#' parameters may therefore accumulate alternative associations.
#'
#' @param db_path Character(1). Path to the DynLib SQLite database.
#' @param ref_expnr Identifier of the reference experiment.
#' @param target_expnr Identifier of the target experiment.
#' @param Assoc NULL, an existing association data frame, or a
#'   path to a tab-delimited association file. If NULL, a new
#'   association table is initialized.
#' @param err Numeric(1). Absolute precursor mass tolerance in Da.
#'   Default is 0.01.
#' @param t.ini Integer(1). Number of compounds considered in
#'   the local alignment window. Default is 5.
#' @param lc.err Numeric(1). Maximum absolute retention-time
#'   prediction error for final compound association, in minutes.
#'   Default is 1.
#' @param rng Numeric(1). Parameter controlling retention-time
#'   outlier removal. Default is 2.
#' @param thr1 Numeric(1). Minimum fraction of reference fragment
#'   ions matched in the target spectrum, between 0 and 1.
#'   Default is 1.
#' @param thr2 Numeric(1). Minimum cosine similarity of matched
#'   fragment intensities, between 0 and 1.
#'   Default is 0.9.
#' @param IntThres Numeric(1). Minimum fragment ion intensity
#'   for spectral comparison. Default is 100.
#' @param startpoint Numeric(1). Parameter controlling the
#'   breakpoint search during piecewise retention-time regression.
#'   Default is 1.
#' @param tol Numeric(1). Absolute fragment mass matching
#'   tolerance in Da. Default is 0.01.
#' @param save_assoc Logical(1). Whether to save the resulting
#'   association table to disk. Saving is performed only when
#'   Assoc is supplied as a file path. Default is FALSE.
#' @param spectrum_type_ref Character(1) or NULL. Spectrum type
#'   used for the reference experiment.
#' @param spectrum_type_target Character(1) or NULL. Spectrum type
#'   used for the target experiment.
#'
#' @return A data frame containing the following columns:
#' \describe{
#'   \item{ref_compound_accession}{Reference compound accession.}
#'   \item{ref_experiment_accession}{Reference experiment accession.}
#'   \item{ref_instrument}{Reference instrument type.}
#'   \item{ref_mode}{Reference ionization mode.}
#'   \item{target_compound_accession}{Target compound accession.}
#'   \item{target_experiment_accession}{Target experiment accession.}
#'   \item{target_instrument}{Target instrument type.}
#'   \item{target_mode}{Target ionization mode.}
#' }
#'
#' @seealso [Aligning_FT_QTOF_SQL()], [Aligning_FTn_FTp_SQL()],
#'   [Aligning_General_SQL()], [match_FTexp_SQL()],
#'   [FillAssocExp_SQL()]
#'
#' @importFrom DBI dbConnect dbDisconnect dbGetQuery
#' @importFrom RSQLite SQLite
#' @importFrom utils write.table
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#' @export
Aligning_Exp_SQL <- function(
    db_path,
    ref_expnr,
    target_expnr,
    Assoc = NULL,
    err = 0.01,
    t.ini = 5,
    lc.err = 1,
    rng = 2,
    thr1 = 1,
    thr2 = 0.9,
    IntThres = 100,
    startpoint = 1,
    tol = 0.01,
    save_assoc = FALSE,
    spectrum_type_ref = NULL,
    spectrum_type_target = NULL
) {
  
  # Check experiment IDs
  if (length(ref_expnr) != 1L || is.na(ref_expnr)) {
    stop("`ref_expnr` must be a single experiment ID.")
  }
  
  if (length(target_expnr) != 1L || is.na(target_expnr)) {
    stop("`target_expnr` must be a single experiment ID.")
  }
  
  
  # Load / initialize Assoc
  assoc <- load_assoc(Assoc)
  Assoc_df <- assoc$Assoc_df
  assoc_file <- assoc$assoc_file
  
  # Database connection
  con <- DBI::dbConnect(
    RSQLite::SQLite(),
    db_path
  )
  
  on.exit(
    DBI::dbDisconnect(con),
    add = TRUE
  )
  
  
  # Check spectrum_type column
  has_spectrum_type <- "spectrum_type" %in%
    DBI::dbListFields(
      con,
      "msms_spectrum"
    )
  
  
  # Check requested spectrum types
  if (has_spectrum_type) {
    
    available_types <- DBI::dbGetQuery(
      con,
      "
      SELECT DISTINCT spectrum_type
      FROM msms_spectrum
      WHERE spectrum_type IS NOT NULL
        AND spectrum_type != ''
      "
    )$spectrum_type
    
    
    if (is.null(spectrum_type_ref)) {
      
      stop(
        "`spectrum_type_ref` must be provided because ",
        "the database contains a `spectrum_type` column. ",
        "Available types: ",
        paste(available_types, collapse = ", ")
      )
    }
    
    
    if (is.null(spectrum_type_target)) {
      
      stop(
        "`spectrum_type_target` must be provided because ",
        "the database contains a `spectrum_type` column. ",
        "Available types: ",
        paste(available_types, collapse = ", ")
      )
    }
    
    
    if (length(spectrum_type_ref) != 1L ||
        is.na(spectrum_type_ref) ||
        !nzchar(spectrum_type_ref)) {
      
      stop(
        "`spectrum_type_ref` must be a single non-empty character value."
      )
    }
    
    
    if (length(spectrum_type_target) != 1L ||
        is.na(spectrum_type_target) ||
        !nzchar(spectrum_type_target)) {
      
      stop(
        "`spectrum_type_target` must be a single non-empty character value."
      )
    }
    
    
    if (!spectrum_type_ref %in% available_types) {
      
      stop(
        "spectrum_type_ref = '",
        spectrum_type_ref,
        "' not found. Available types: ",
        paste(available_types, collapse = ", ")
      )
    }
    
    
    if (!spectrum_type_target %in% available_types) {
      
      stop(
        "spectrum_type_target = '",
        spectrum_type_target,
        "' not found. Available types: ",
        paste(available_types, collapse = ", ")
      )
    }
  }
  
  
  # Check experiments
  experiments <- DBI::dbGetQuery(
    con,
    "
  SELECT expid, mode
  FROM experiment
  WHERE expid IN (?, ?)
  ",
    params = list(
      as.character(ref_expnr),
      as.character(target_expnr)
    )
  )
  
  
  if (!ref_expnr %in% experiments$expid) {
    stop(
      "Reference experiment ",
      ref_expnr,
      " not found."
    )
  }
  
  
  if (!target_expnr %in% experiments$expid) {
    stop(
      "Target experiment ",
      target_expnr,
      " not found."
    )
  }
  
  
  ref_mode <- experiments$mode[
    experiments$expid == ref_expnr
  ][1]
  
  target_mode <- experiments$mode[
    experiments$expid == target_expnr
  ][1]
  
  
  # This function is for same-polarity experiments
  if (tolower(ref_mode) != tolower(target_mode)) {
    
    stop(
      "Aligning_Exp_SQL() is intended for experiments ",
      "with the same polarity. Found: ",
      ref_mode,
      " and ",
      target_mode,
      "."
    )
  }
  
  
  # Initial LC alignment
  LCal <- Aligning_General_SQL(
    FT_con = con,
    QTOF_con = con,
    FT_expnr = ref_expnr,
    QTOF_expnr = target_expnr,
    err = err,
    t.ini = t.ini
  )
  
  
  if (is.null(LCal) || nrow(LCal) == 0) {
    warning("No initial alignment candidates found.")
    return(Assoc_df)
  }
  
  
  # MS2 matching
  LCal <- match_FTexp_SQL(
    LCal = LCal,
    con = con,
    expnr1 = ref_expnr,
    expnr2 = target_expnr,
    thr1 = thr1,
    thr2 = thr2,
    IntThres = IntThres,
    tol = tol,
    spectrum_type_ref = spectrum_type_ref,
    spectrum_type_target = spectrum_type_target
  )
  
  
  if (is.null(LCal) || nrow(LCal) == 0) {
    warning(
      "No candidates remained after MS2 matching."
    )
    return(Assoc_df)
  }
  
  
  # Remove RT outliers
  LCal <- RemoveOutliers(
    LCal,
    rng
  )
  
  
  if (is.null(LCal) || nrow(LCal) == 0) {
    warning(
      "No candidates remained after outlier removal."
    )
    return(Assoc_df)
  }
  
  
  # Piecewise regression
  rg <- RegressionPie_LCalign_SQL(
    LCal,
    startpoint
  )
  
  
  if (interactive() && capabilities("cairo")) {
    try(
      PlotPie_LCalign(
        LCal,
        rg
      ),
      silent = TRUE
    )
  }
  
  
  # Final associations
  Assoc_df <- FillAssocExp_SQL(
    con = con,
    Assoc = Assoc_df,
    ref_expnr = ref_expnr,
    target_expnr = target_expnr,
    rg = rg,
    lc.err = lc.err,
    err = err,
    thr1 = thr1,
    thr2 = thr2,
    IntThres = IntThres,
    tol = tol,
    spectrum_type_ref = spectrum_type_ref,
    spectrum_type_target = spectrum_type_target
  )
  
  # Save association file
  if (save_assoc && !is.null(assoc_file)) {
    
    utils::write.table(
      Assoc_df,
      file = assoc_file,
      sep = "\t",
      row.names = FALSE,
      quote = FALSE
    )
  }
  
  
  return(Assoc_df)
}