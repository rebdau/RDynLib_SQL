#' Align LC-MS experiments across DynLib databases
#'
#' Aligns LC-MS experiments stored in different DynLib databases,
#' acquired using the same or different instruments and in the
#' same or opposite ionization modes.
#'
#' Alignment is based on precursor masses, retention times and
#' MS2 fragment matching. Identified compound associations are
#' stored using persistent compound and experiment accessions.
#'
#' @details
#' The alignment procedure consists of five successive steps:
#'
#' 1. Initial local alignment using `align_initial_candidates_SQL()`,
#'    based on precursor mass matching and local retention-time
#'    consistency.
#' 2. Spectral filtering of candidate pairs using
#'    `match_alignment_MS2()` and the `minPeaks` threshold.
#' 3. Removal of retention-time outliers using `RemoveOutliers()`.
#' 4. Robust piecewise retention-time regression using
#'    `RegressionPie_LCalign_SQL()`.
#' 5. Final compound association using `fill_alignment_assoc()`,
#'    based on precursor mass, predicted retention time and,
#'    optionally, MS2 fragment matching.
#'
#' The ionization modes of the reference and target experiments
#' are automatically retrieved from the corresponding databases.
#'
#' Fragment matching is based on the fraction of reference
#' fragment ions also found in the target spectrum.
#' Additional target fragment ions do not penalize the matching ratio.
#'
#' When `fragment_resolution = "unit"`, fragment masses from both
#' experiments are rounded to integers. This option should be
#' used when at least one of the two experiments contains
#' unit-resolution fragmentation spectra.
#'
#' When `fragment_resolution = "high"`, fragment masses are
#' compared without integer rounding. This option requires
#' high-resolution fragmentation spectra in both experiments.
#'
#' For opposite-polarity alignment, precursor masses are corrected
#' by approximately 2.014553 Da. Fragment masses are corrected by
#' 2 Da or 2.014553 Da for unit- or high-resolution matching,
#' respectively. These corrections assume corresponding singly
#' charged protonated and deprotonated ions.
#'
#' When `final_spectral_matching = TRUE`, final candidate compounds
#' must satisfy the precursor mass, retention-time and spectral
#' matching criteria. Candidates are ranked by increasing
#' retention-time error, decreasing spectral matching ratio
#' and increasing precursor mass error.
#'
#' When `final_spectral_matching = FALSE`, final compound
#' association is based only on precursor mass and predicted
#' retention time. Candidates are ranked by increasing
#' retention-time error and increasing precursor mass error.
#'
#' Spectral matching during the initial alignment remains
#' mandatory, irrespective of `final_spectral_matching`.
#'
#' Only the highest-ranked target candidate is retained for each
#' reference compound during a given alignment run. Multiple
#' reference compounds may be associated with the same target
#' compound.
#'
#'
#' @param ref_path `character(1)` Path to the reference SQLite
#'   database.
#' @param target_path `character(1)` Path to the target SQLite
#'   database.
#' @param ref_expnr Reference experiment identifier (`expid`).
#' @param target_expnr Target experiment identifier (`expid`).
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
#'   compound association. Ignored when
#'   `final_spectral_matching = FALSE`. Default is 0.01.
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
#' @param spectrum_type_ref `character(1)` Spectrum type used for
#'   reference MS2 matching. Required if the reference database
#'   contains a `spectrum_type` column; otherwise ignored.
#' @param spectrum_type_target `character(1)` Spectrum type used for
#'   target MS2 matching. Required if the target database
#'   contains a `spectrum_type` column; otherwise ignored.
#' @param fragment_resolution `character(1)` Fragment mass
#'   resolution used for spectral matching: `"unit"` or `"high"`.
#'   Use `"unit"` if at least one experiment contains unit-resolution
#'   fragment spectra, irrespective of precursor mass resolution.
#'   Use `"high"` only when both experiments contain high-resolution
#'   fragment spectra. Default is `"unit"`.
#' @param tol `numeric(1)` Absolute fragment m/z matching tolerance
#'   in Da, applied after resolution-dependent preprocessing and
#'   polarity correction. Default is 0.01.
#' @param final_spectral_matching `logical(1)` Whether to require
#'   MS2 spectral similarity during final compound association.
#'   If FALSE, final associations are based exclusively on
#'   precursor mass and predicted retention time.
#'   Default is TRUE. Initial MS2 matching for retention-time regression is
#'   performed regardless of this setting.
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
#' @seealso [Aligning_Exp_SQL()], [getAlignedCompounds()]
#'
#' @importFrom DBI dbGetQuery dbConnect dbDisconnect
#' @importFrom RSQLite SQLite
#' @importFrom utils write.table
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#' @export
Aligning_CrossDB_SQL <- function(
    ref_path,
    target_path,
    ref_expnr,
    target_expnr,
    Assoc = NULL,
    err = 0.02,
    t.ini = 5,
    lc.err = 1,
    rng = 2,
    minIon = 0.01,
    minPeaks = 0.6,
    startpoint = 1,
    save_assoc = FALSE,
    spectrum_type_ref = NULL,
    spectrum_type_target = NULL,
    fragment_resolution = c("unit", "high"),
    tol = 0.01,
    final_spectral_matching = TRUE
) {
  
  fragment_resolution <- match.arg(fragment_resolution)
  
  if (!is.logical(final_spectral_matching) ||
      length(final_spectral_matching) != 1L ||
      is.na(final_spectral_matching)) {
    stop("final_spectral_matching must be TRUE or FALSE.")
  }
  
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
  
  # Database connections
  ref_con <- DBI::dbConnect(
    RSQLite::SQLite(),
    ref_path
  )
  
  target_con <- DBI::dbConnect(
    RSQLite::SQLite(),
    target_path
  )
  
  on.exit({
    DBI::dbDisconnect(ref_con)
    DBI::dbDisconnect(target_con)
  }, add = TRUE)
  
  
  # Check spectrum_type columns
  has_type_ref <- "spectrum_type" %in%
    DBI::dbListFields(
      ref_con,
      "msms_spectrum"
    )
  
  has_type_target <- "spectrum_type" %in%
    DBI::dbListFields(
      target_con,
      "msms_spectrum"
    )
  
  
  # Check ref spectrum type
  if (has_type_ref) {
    
    available_types_ref <- DBI::dbGetQuery(
      ref_con,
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
        "the ref database contains a `spectrum_type` column. ",
        "Available types: ",
        paste(available_types_ref, collapse = ", ")
      )
    }
    
    
    if (length(spectrum_type_ref) != 1L ||
        is.na(spectrum_type_ref) ||
        !nzchar(spectrum_type_ref)) {
      
      stop(
        "`spectrum_type_ref` must be a single non-empty character value."
      )
    }
    
    
    if (!spectrum_type_ref %in% available_types_ref) {
      
      stop(
        "spectrum_type_ref = '",
        spectrum_type_ref,
        "' not found. Available types: ",
        paste(available_types_ref, collapse = ", ")
      )
    }
  }
  
  
  # Check target spectrum type
  if (has_type_target) {
    
    available_types_target <- DBI::dbGetQuery(
      target_con,
      "
      SELECT DISTINCT spectrum_type
      FROM msms_spectrum
      WHERE spectrum_type IS NOT NULL
        AND spectrum_type != ''
      "
    )$spectrum_type
    
    
    if (is.null(spectrum_type_target)) {
      
      stop(
        "`spectrum_type_target` must be provided because ",
        "the target database contains a `spectrum_type` column. ",
        "Available types: ",
        paste(available_types_target, collapse = ", ")
      )
    }
    
    
    if (length(spectrum_type_target) != 1L ||
        is.na(spectrum_type_target) ||
        !nzchar(spectrum_type_target)) {
      
      stop(
        "`spectrum_type_target` must be a single non-empty character value."
      )
    }
    
    
    if (!spectrum_type_target %in% available_types_target) {
      
      stop(
        "spectrum_type_target = '",
        spectrum_type_target,
        "' not found. Available types: ",
        paste(available_types_target, collapse = ", ")
      )
    }
  }
  
  
  # Detect experiment polarities
  polarity_ref <- get_experiment_polarity(
    ref_con, ref_expnr
  )
  
  polarity_target <- get_experiment_polarity(
    target_con, target_expnr
  )
  
  # Initial LC alignment
  LCal <- align_initial_candidates_SQL(
    ref_con = ref_con,
    target_con = target_con,
    ref_expnr = ref_expnr,
    target_expnr = target_expnr,
    err = err,
    t.ini = t.ini
  )
  
  
  if (is.null(LCal) || nrow(LCal) == 0) {
    warning("No initial alignment candidates found.")
    return(Assoc_df)
  }
  
  
  # MS2 matching
  LCal <- match_alignment_MS2(
    LCal = LCal,
    ref_con = ref_con,
    target_con = target_con,
    ref_expnr = ref_expnr,
    target_expnr = target_expnr,
    polarity_ref = polarity_ref,
    polarity_target = polarity_target,
    minPeaks = minPeaks,
    spectrum_type_ref = spectrum_type_ref,
    spectrum_type_target = spectrum_type_target,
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
  Assoc_df <- fill_alignment_assoc(
    ref_con = ref_con,
    target_con = target_con,
    Assoc = Assoc_df,
    ref_expnr = ref_expnr,
    target_expnr = target_expnr,
    cutoff = 1,
    rg = rg,
    lc.err = lc.err,
    err = err,
    minIon = minIon,
    polarity_ref = polarity_ref,
    polarity_target = polarity_target,
    spectrum_type_ref = spectrum_type_ref,
    spectrum_type_target = spectrum_type_target,
    fragment_resolution = fragment_resolution,
    tol = tol,
    final_spectral_matching = final_spectral_matching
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