#' Align experiments acquired in negative and positive ionization modes
#'
#' Aligns compounds detected in negative and positive ionization modes
#' using precursor m/z, retention times and MS2 fragment matching.
#' The negative-mode experiment is always used as the reference.
#' The function supports alignment of FTMS or QTOF experiments.
#'
#' @param FTn_path Character(1). Path to the negative-mode DynLib
#'   SQLite database.
#' @param FTp_path Character(1). Path to the positive-mode DynLib
#'   SQLite database.
#' @param FTn_expnr Identifier of the negative-mode reference experiment.
#' @param FTp_expnr Identifier of the positive-mode target experiment.
#' @param Assoc NULL, a data.frame containing existing associations,
#'   or a character string specifying the path to a tab-delimited
#'   association file. If NULL or if the specified file does not exist,
#'   an empty association table is initialized.
#' @param err Numeric(1). Absolute precursor m/z tolerance in Da,
#'   applied after correction for the difference between ionization
#'   modes. Defaults to 0.02.
#' @param t.ini Numeric(1). Parameter controlling the number of
#'   neighboring peaks considered during the initial local alignment
#'   performed by `Aligning_General_SQL()`. Defaults to 5.
#' @param lc.err Numeric(1). Maximum absolute deviation from the
#'   predicted target retention time during final compound association.
#'   Defaults to 1.
#' @param rng Numeric(1). Number of standard deviations used to
#'   define the outlier cutoff during retention-time outlier removal.
#'   Defaults to 2.
#' @param minIon Numeric(1) between 0 and 1. Minimum proportion of
#'   negative-mode fragment ions matched in the positive-mode spectrum
#'   required for final compound association. Defaults to 0.01.
#' @param minPeaks Numeric(1) between 0 and 1. Minimum proportion of
#'   negative-mode fragment ions matched in the positive-mode spectrum
#'   required to retain compound pairs for retention-time regression.
#'   Defaults to 0.6.
#' @param startpoint Numeric(1). Minimum retention time considered
#'   for the first breakpoint in the piecewise linear regression.
#'   Defaults to 1.
#' @param save_assoc Logical(1). If TRUE and `Assoc` specifies a file
#'   path, the updated association table is written to that file.
#'   Defaults to FALSE.
#' @param spectrum_type_FTn Character(1) or NULL. Spectrum type used
#'   for MS2 fragment retrieval in the negative-mode experiment.
#'   Must be specified if the database contains a `spectrum_type`
#'   column. Otherwise, no spectrum-type filtering is applied.
#' @param spectrum_type_FTp Character(1) or NULL. Spectrum type used
#'   for MS2 fragment retrieval in the positive-mode experiment.
#'   Must be specified if the database contains a `spectrum_type`
#'   column. Otherwise, no spectrum-type filtering is applied.
#' @param fragment_resolution Character specifying fragment mass
#'   resolution: `"unit"` for nominal fragment masses or `"high"`
#'   for accurate fragment masses. Defaults to `"unit"`.
#'   When comparing unit-resolution and high-resolution spectra,
#'   use `"unit"` to perform matching based on nominal fragment
#'   masses in both spectra.
#'
#' @details
#' The alignment procedure consists of five successive steps:
#'
#' \enumerate{
#'   \item Initial local alignment using `Aligning_General_SQL()`.
#'   Potential compound pairs are identified based on precursor m/z
#'   and retention-time relationships, accounting for the difference
#'   between negative and positive ionization modes.
#'
#'   \item Spectral validation using `matchNegPos_SQL()`.
#'   Initial compound pairs are retained if their MS2 fragment
#'   matching ratio is greater than or equal to `minPeaks`.
#'
#'   \item Retention-time outlier removal using `RemoveOutliers()`.
#'   Compound pairs with inconsistent retention-time differences
#'   are excluded.
#'
#'   \item Retention-time regression using
#'   `RegressionPie_LCalign_SQL()`.
#'   A robust piecewise linear regression model with up to two
#'   breakpoints is fitted to the retained compound pairs.
#'
#'   \item Final compound association using `FillAssocFTnFTpn_SQL()`.
#'   Candidate compounds are identified based on precursor m/z
#'   and predicted retention times. Candidates are retained if
#'   their MS2 fragment matching ratio is greater than or equal
#'   to `minIon`. Validated candidates are ranked by increasing
#'   retention-time deviation, decreasing spectral matching ratio
#'   and increasing precursor m/z deviation. The highest-ranked
#'   candidate is retained for each reference compound.
#' }
#'
#' Precursor m/z correction assumes singly charged deprotonated
#' and protonated molecules (`[M-H]-` and `[M+H]+`, respectively).
#'
#' MS2 fragment matching is performed using a mass shift of 2 Da
#' for nominal fragment masses or 2.014553 Da for accurate fragment
#' masses. In unit-resolution mode, fragment m/z values from both
#' spectra are rounded to nominal masses before comparison.
#'
#' The spectral matching ratio is calculated as the proportion of
#' negative-mode fragment ions having a corresponding fragment ion
#' in the positive-mode spectrum after mass-shift correction.
#' This ratio is directional and is not a symmetric spectral
#' similarity score.
#'
#' The parameters `minPeaks` and `minIon` allow independent control
#' of spectral validation during retention-time regression and
#' final compound association, respectively. A more stringent
#' threshold may be used for regression than for final association.
#'
#' Multiple reference compounds may be associated with the same
#' target compound. A one-to-one correspondence is not enforced.
#'
#' Both databases must contain persistent compound and experiment
#' accession numbers.
#'
#' @return A `data.frame` containing existing and newly identified
#'   compound associations with the following columns:
#' \describe{
#'   \item{ref_compound_accession}{Reference compound accession.}
#'   \item{ref_experiment_accession}{Reference experiment accession.}
#'   \item{ref_instrument}{Reference instrument.}
#'   \item{ref_mode}{Reference ionization mode.}
#'   \item{target_compound_accession}{Target compound accession.}
#'   \item{target_experiment_accession}{Target experiment accession.}
#'   \item{target_instrument}{Target instrument.}
#'   \item{target_mode}{Target ionization mode.}
#' }
#'
#' Associations are based on persistent accession numbers rather
#' than database-specific identifiers or filenames. They remain valid
#' after database merging or renaming, provided that accession
#' numbers are preserved.
#'
#' New associations are added only if the corresponding combination
#' of reference and target compound and experiment accessions is not
#' already present in the association table. Existing associations
#' are preserved.
#'
#' @seealso [Aligning_FT_QTOF_SQL()], [Aligning_Exp_SQL()]
#'
#' @importFrom DBI dbGetQuery dbConnect dbDisconnect
#' @importFrom RSQLite SQLite
#' @importFrom utils write.table
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#'
#' @export
Aligning_FTn_FTp_SQL <- function(
    FTn_path, FTp_path, FTn_expnr, FTp_expnr,
    Assoc = NULL,
    err = 0.02,
    t.ini = 5,
    lc.err = 1,
    rng = 2,
    minIon = 0.01,
    minPeaks = 0.6,
    startpoint = 1,
    save_assoc = FALSE,
    spectrum_type_FTn = NULL,
    spectrum_type_FTp = NULL,
    fragment_resolution = c("unit", "high")
) {
  
  fragment_resolution <- match.arg(fragment_resolution)
  
  # Load / initialize Assoc
  assoc <- load_assoc(Assoc)
  Assoc_df <- assoc$Assoc_df
  assoc_file <- assoc$assoc_file
  
  
  # Database connections
  FTn_con <- DBI::dbConnect(
    RSQLite::SQLite(),
    FTn_path
  )
  
  FTp_con <- DBI::dbConnect(
    RSQLite::SQLite(),
    FTp_path
  )
  
  on.exit({
    DBI::dbDisconnect(FTn_con)
    DBI::dbDisconnect(FTp_con)
  }, add = TRUE)
  
  
  
  
  # Check spectrum_type columns
  has_type_FTn <- "spectrum_type" %in%
    DBI::dbListFields(
      FTn_con,
      "msms_spectrum"
    )
  
  has_type_FTp <- "spectrum_type" %in%
    DBI::dbListFields(
      FTp_con,
      "msms_spectrum"
    )
  
  
  # Check spectrum_type arguments
  if (has_type_FTn && is.null(spectrum_type_FTn)) {
    
    available_types <- DBI::dbGetQuery(
      FTn_con,
      "
      SELECT DISTINCT spectrum_type
      FROM msms_spectrum
      WHERE spectrum_type IS NOT NULL
      "
    )$spectrum_type
    
    stop(
      "`spectrum_type_FTn` must be provided. ",
      "Available spectrum types: ",
      paste(available_types, collapse = ", ")
    )
  }
  
  
  if (has_type_FTp && is.null(spectrum_type_FTp)) {
    
    available_types <- DBI::dbGetQuery(
      FTp_con,
      "
      SELECT DISTINCT spectrum_type
      FROM msms_spectrum
      WHERE spectrum_type IS NOT NULL
      "
    )$spectrum_type
    
    stop(
      "`spectrum_type_FTp` must be provided. ",
      "Available spectrum types: ",
      paste(available_types, collapse = ", ")
    )
  }
  
  
  # Check that requested spectrum types exist
  if (has_type_FTn) {
    
    available_types <- DBI::dbGetQuery(
      FTn_con,
      "
      SELECT DISTINCT spectrum_type
      FROM msms_spectrum
      WHERE spectrum_type IS NOT NULL
      "
    )$spectrum_type
    
    if (!spectrum_type_FTn %in% available_types) {
      stop(
        "spectrum_type_FTn = '",
        spectrum_type_FTn,
        "' not found. Available types: ",
        paste(available_types, collapse = ", ")
      )
    }
  }
  
  
  if (has_type_FTp) {
    
    available_types <- DBI::dbGetQuery(
      FTp_con,
      "
      SELECT DISTINCT spectrum_type
      FROM msms_spectrum
      WHERE spectrum_type IS NOT NULL
      "
    )$spectrum_type
    
    if (!spectrum_type_FTp %in% available_types) {
      stop(
        "spectrum_type_FTp = '",
        spectrum_type_FTp,
        "' not found. Available types: ",
        paste(available_types, collapse = ", ")
      )
    }
  }
  
  
  # Experiment mode
  ftn_mode <- DBI::dbGetQuery(
    FTn_con,
    sprintf(
      "SELECT mode
       FROM experiment
       WHERE expid = %d",
      FTn_expnr
    )
  )$mode
  
  
  ftp_mode <- DBI::dbGetQuery(
    FTp_con,
    sprintf(
      "SELECT mode
       FROM experiment
       WHERE expid = %d",
      FTp_expnr
    )
  )$mode
  
  
  if (!length(ftn_mode)) {
    stop(
      "FTn experiment ",
      FTn_expnr,
      " not found."
    )
  }
  
  if (!length(ftp_mode)) {
    stop(
      "FTp experiment ",
      FTp_expnr,
      " not found."
    )
  }
  
  
  # Detect polarity
  ftn_mode <- tolower(ftn_mode[1])
  ftp_mode <- tolower(ftp_mode[1])
  
  negative_values <- c(
    "neg",
    "negative",
    "-",
    "negativ"
  )
  
  polarity_ftn <- ifelse(
    ftn_mode %in% negative_values,
    0,
    1
  )
  
  polarity_ftp <- ifelse(
    ftp_mode %in% negative_values,
    0,
    1
  )
  
  
  # Initial LC alignment
  LCal <- Aligning_General_SQL(
    FT_con = FTn_con,
    QTOF_con = FTp_con,
    FT_expnr = FTn_expnr,
    QTOF_expnr = FTp_expnr,
    err = err,
    t.ini = t.ini
  )
  
  
  if (is.null(LCal) || nrow(LCal) == 0) {
    warning(
      "No initial alignment candidates found."
    )
    return(Assoc_df)
  }
  
  
  # MS2 matching
  LCal <- matchNegPos_SQL(
    LCal = LCal,
    FTn_con = FTn_con,
    FTp_con = FTp_con,
    FTn_expnr = FTn_expnr,
    FTp_expnr = FTp_expnr,
    polarity_ftn = polarity_ftn,
    polarity_ftp = polarity_ftp,
    minPeaks = minPeaks,
    spectrum_type_FTn = spectrum_type_FTn,
    spectrum_type_FTp = spectrum_type_FTp,
    fragment_resolution = fragment_resolution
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
  
  
  # Fill associations
  Assoc_df <- FillAssocFTnFTpn_SQL(
    FTn_con = FTn_con,
    FTp_con = FTp_con,
    Assoc = Assoc_df,
    FTn_expnr = FTn_expnr,
    FTp_expnr = FTp_expnr,
    cutoff = 1,
    rg = rg,
    lc.err = lc.err,
    err = err,
    minIon = minIon,
    polarity_ftn = polarity_ftn,
    polarity_ftp = polarity_ftp,
    spectrum_type_FTn = spectrum_type_FTn,
    spectrum_type_FTp = spectrum_type_FTp,
    fragment_resolution = fragment_resolution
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