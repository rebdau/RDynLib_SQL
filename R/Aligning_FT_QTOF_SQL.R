#' Align FTMS and QTOF experiments
#'
#' Aligns FTMS and QTOF LC-MS experiments acquired in the same or
#' opposite ionization modes using precursor masses, retention times
#' and MS2 fragment matching. Identified compound associations are
#' stored using persistent compound and experiment accessions.
#'
#' @details
#' The alignment procedure consists of five successive steps:
#'
#' 1. Initial local alignment using [Aligning_General_SQL()], based
#'    on precursor mass matching and local retention-time consistency.
#' 2. Spectral filtering of candidate pairs using [matchFTSyn_SQL()]
#'    and the `minPeaks` threshold.
#' 3. Removal of retention-time outliers using `RemoveOutliers()`.
#' 4. Robust piecewise retention-time regression using
#'    `RegressionPie_LCalign_SQL()`.
#' 5. Final compound association using [FillAssocFTnQTOFn_SQL()],
#'    based on precursor mass, predicted retention time and MS2
#'    fragment matching with the `minIon` threshold.
#'
#' Fragment matching is based on the fraction of reference FTMS
#' fragment ions also found in the target QTOF spectrum.
#' Additional target fragment ions do not penalize the matching ratio.
#'
#' When `fragment_resolution = "unit"`, fragment masses from both
#' experiments are rounded to integers. This option should also be
#' used when only one of the two experiments contains unit-resolution
#' fragmentation spectra.
#'
#' When `fragment_resolution = "high"`, fragment masses are compared
#' without integer rounding.
#'
#' For opposite-polarity alignment, precursor masses are corrected
#' by approximately 2.014553 Da. Fragment masses are corrected by
#' 2 Da or 2.014553 Da for unit- or high-resolution matching,
#' respectively. These corrections assume corresponding singly
#' charged protonated and deprotonated ions.
#'
#' Final candidate compounds satisfying the precursor mass,
#' retention-time and spectral matching criteria are ranked by
#' increasing retention-time error, decreasing spectral matching
#' ratio and increasing precursor mass error.
#'
#' Only the highest-ranked target candidate is retained for each
#' reference compound during a given alignment run. Multiple
#' reference compounds may be associated with the same target
#' compound.
#'
#' @param FT_path `character(1)` Path to the reference FTMS SQLite
#'   database.
#' @param QTOF_path `character(1)` Path to the target QTOF SQLite
#'   database.
#' @param FT_expnr Reference FTMS experiment identifier (`expid`).
#' @param QTOF_expnr Target QTOF experiment identifier (`expid`).
#' @param Assoc `NULL`, a data.frame containing existing compound
#'   associations, or the path to a tab-delimited association file.
#'   If `NULL` or if the specified file does not exist, an empty
#'   association table is initialized.
#' @param err `numeric(1)` Absolute precursor m/z matching tolerance
#'   in Da. Default is 0.02.
#' @param t.ini `integer(1)` Number of neighboring reference
#'   compounds considered in each local alignment window.
#'   Default is 5.
#' @param lc.err `numeric(1)` Maximum absolute retention-time
#'   deviation from the predicted target retention time.
#'   Default is 1.
#' @param rng `numeric(1)` Number of standard deviations used
#'   to define the retention-time outlier cutoff.
#'   Default is 2.
#' @param minIon `numeric(1)` Minimum fraction of reference MS2
#'   fragment ions matched in the target spectrum for final
#'   compound association. Default is 0.01.
#' @param minPeaks `numeric(1)` Minimum fraction of reference MS2
#'   fragment ions matched in the target spectrum for retaining
#'   candidate pairs before retention-time regression.
#'   Default is 0.6.
#' @param startpoint `numeric(1)` Minimum retention time considered
#'   for the first knot in the piecewise regression.
#'   Default is 1.
#' @param save_assoc `logical(1)` Whether to write the updated
#'   association table to disk. Saving requires `Assoc` to be
#'   provided as a file path. Default is FALSE.
#' @param spectrum_type_FT `character(1)` Spectrum type used for
#'   FTMS MS2 matching. Required if the FTMS database contains a
#'   `spectrum_type` column; otherwise ignored.
#' @param spectrum_type_QTOF `character(1)` Spectrum type used for
#'   QTOF MS2 matching. Required if the QTOF database contains a
#'   `spectrum_type` column; otherwise ignored.
#' @param fragment_resolution `character(1)` Fragment mass
#'   resolution used for spectral matching: `"unit"` or `"high"`.
#'   Default is `"unit"`.
#' @param tol `numeric(1)` Absolute fragment m/z matching tolerance
#'   in Da, applied after resolution-dependent preprocessing and
#'   polarity correction. Default is 0.01.
#'
#' @return A data.frame containing existing and newly identified
#'   compound associations with the following columns:
#'
#' - `ref_compound_accession`: Reference compound accession.
#' - `ref_experiment_accession`: Reference experiment accession.
#' - `ref_instrument`: Reference instrument.
#' - `ref_mode`: Reference ionization mode.
#' - `target_compound_accession`: Target compound accession.
#' - `target_experiment_accession`: Target experiment accession.
#' - `target_instrument`: Target instrument.
#' - `target_mode`: Target ionization mode.
#'
#' Associations are based on persistent accession numbers rather
#' than database-specific identifiers or filenames. They remain
#' valid after database merging or renaming, provided that accession
#' numbers are preserved.
#'
#' New associations are added only if the corresponding combination
#' of reference and target compound and experiment accessions is
#' not already present. Existing associations are not replaced.
#'
#' @seealso [Aligning_FTn_FTp_SQL()], [Aligning_Exp_SQL()],
#'   [Aligning_General_SQL()], [matchFTSyn_SQL()],
#'   [FillAssocFTnQTOFn_SQL()]
#'
#' @importFrom DBI dbGetQuery dbConnect dbDisconnect
#' @importFrom RSQLite SQLite
#' @importFrom utils write.table
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#' @export
Aligning_FT_QTOF_SQL <- function(
    FT_path,
    QTOF_path,
    FT_expnr,
    QTOF_expnr,
    Assoc = NULL,
    err = 0.02,
    t.ini = 5,
    lc.err = 1,
    rng = 2,
    minIon = 0.01,
    minPeaks = 0.6,
    startpoint = 1,
    save_assoc = FALSE,
    spectrum_type_FT = NULL,
    spectrum_type_QTOF = NULL,
    fragment_resolution = c("unit", "high"),
    tol = 0.01
) {
  
  fragment_resolution <- match.arg(fragment_resolution)
  
  # Check experiment IDs
  if (length(FT_expnr) != 1L || is.na(FT_expnr)) {
    stop("`FT_expnr` must be a single experiment ID.")
  }
  
  if (length(QTOF_expnr) != 1L || is.na(QTOF_expnr)) {
    stop("`QTOF_expnr` must be a single experiment ID.")
  }
  
  
  # Load / initialize Assoc
  assoc <- load_assoc(Assoc)
  Assoc_df <- assoc$Assoc_df
  assoc_file <- assoc$assoc_file
  
  # Database connections
  FT_con <- DBI::dbConnect(
    RSQLite::SQLite(),
    FT_path
  )
  
  QTOF_con <- DBI::dbConnect(
    RSQLite::SQLite(),
    QTOF_path
  )
  
  on.exit({
    DBI::dbDisconnect(FT_con)
    DBI::dbDisconnect(QTOF_con)
  }, add = TRUE)
  
  
  # Check spectrum_type columns
  has_type_FT <- "spectrum_type" %in%
    DBI::dbListFields(
      FT_con,
      "msms_spectrum"
    )
  
  has_type_QTOF <- "spectrum_type" %in%
    DBI::dbListFields(
      QTOF_con,
      "msms_spectrum"
    )
  
  
  # Check FT spectrum type
  if (has_type_FT) {
    
    available_types_FT <- DBI::dbGetQuery(
      FT_con,
      "
      SELECT DISTINCT spectrum_type
      FROM msms_spectrum
      WHERE spectrum_type IS NOT NULL
        AND spectrum_type != ''
      "
    )$spectrum_type
    
    
    if (is.null(spectrum_type_FT)) {
      
      stop(
        "`spectrum_type_FT` must be provided because ",
        "the FT database contains a `spectrum_type` column. ",
        "Available types: ",
        paste(available_types_FT, collapse = ", ")
      )
    }
    
    
    if (length(spectrum_type_FT) != 1L ||
        is.na(spectrum_type_FT) ||
        !nzchar(spectrum_type_FT)) {
      
      stop(
        "`spectrum_type_FT` must be a single non-empty character value."
      )
    }
    
    
    if (!spectrum_type_FT %in% available_types_FT) {
      
      stop(
        "spectrum_type_FT = '",
        spectrum_type_FT,
        "' not found. Available types: ",
        paste(available_types_FT, collapse = ", ")
      )
    }
  }
  
  
  # Check QTOF spectrum type
  if (has_type_QTOF) {
    
    available_types_QTOF <- DBI::dbGetQuery(
      QTOF_con,
      "
      SELECT DISTINCT spectrum_type
      FROM msms_spectrum
      WHERE spectrum_type IS NOT NULL
        AND spectrum_type != ''
      "
    )$spectrum_type
    
    
    if (is.null(spectrum_type_QTOF)) {
      
      stop(
        "`spectrum_type_QTOF` must be provided because ",
        "the QTOF database contains a `spectrum_type` column. ",
        "Available types: ",
        paste(available_types_QTOF, collapse = ", ")
      )
    }
    
    
    if (length(spectrum_type_QTOF) != 1L ||
        is.na(spectrum_type_QTOF) ||
        !nzchar(spectrum_type_QTOF)) {
      
      stop(
        "`spectrum_type_QTOF` must be a single non-empty character value."
      )
    }
    
    
    if (!spectrum_type_QTOF %in% available_types_QTOF) {
      
      stop(
        "spectrum_type_QTOF = '",
        spectrum_type_QTOF,
        "' not found. Available types: ",
        paste(available_types_QTOF, collapse = ", ")
      )
    }
  }
  
  
  # Detect experiment polarities
  polarity_ft <- get_experiment_polarity(
    FT_con, FT_expnr
  )
  
  polarity_qtof <- get_experiment_polarity(
    QTOF_con, QTOF_expnr
  )
  
  # Initial LC alignment
  LCal <- Aligning_General_SQL(
    FT_con = FT_con,
    QTOF_con = QTOF_con,
    FT_expnr = FT_expnr,
    QTOF_expnr = QTOF_expnr,
    err = err,
    t.ini = t.ini
  )
  
  
  if (is.null(LCal) || nrow(LCal) == 0) {
    warning("No initial alignment candidates found.")
    return(Assoc_df)
  }
  
  
  # MS2 matching
  LCal <- matchFTSyn_SQL(
    LCal = LCal,
    FT_con = FT_con,
    QTOF_con = QTOF_con,
    FT_expnr = FT_expnr,
    QTOF_expnr = QTOF_expnr,
    polarity_ft = polarity_ft,
    polarity_qtof = polarity_qtof,
    minPeaks = minPeaks,
    spectrum_type_FT = spectrum_type_FT,
    spectrum_type_QTOF = spectrum_type_QTOF,
    fragment_resolution = fragment_resolution,
    tol = tol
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
  
  
  # Regression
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
  
  
  # Fill association table
  Assoc_df <- FillAssocFTnQTOFn_SQL(
    FT_con = FT_con,
    QTOF_con = QTOF_con,
    Assoc = Assoc_df,
    FT_expnr = FT_expnr,
    QTOF_expnr = QTOF_expnr,
    cutoff = 1,
    rg = rg,
    lc.err = lc.err,
    err = err,
    minIon = minIon,
    polarity_ft = polarity_ft,
    polarity_qtof = polarity_qtof,
    spectrum_type_FT = spectrum_type_FT,
    spectrum_type_QTOF = spectrum_type_QTOF,
    fragment_resolution = fragment_resolution,
    tol = tol
  )
  
  
  # Save associations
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