#' Filter candidate compound pairs by MS2 spectral similarity
#'
#' Filters candidate compound pairs obtained during initial local
#' alignment of two experiments stored in the same DynLib SQLite
#' database and acquired in the same ionization mode.
#'
#' @details
#' MS2 fragment masses and intensities are retrieved for the
#' selected experiments and spectrum types. Fragment ions below
#' the specified minimum intensity threshold are excluded.
#'
#' For each reference fragment ion, the closest target fragment
#' ion within the specified mass tolerance is selected.
#' No fragment mass shift or rounding is applied.
#'
#' Two spectral similarity criteria are calculated:
#'
#' - Fragment matching ratio: the fraction of reference fragment
#'   ions matched in the target spectrum.
#' - Cosine similarity: the cosine similarity calculated using
#'   the intensities of matched fragment ions only.
#'
#' Both spectra must contain at least two retained fragment ions,
#' and at least two reference fragment ions must be matched.
#' Candidate compound pairs are retained only when both spectral
#' similarity thresholds are satisfied.
#'
#' The matching ratio is asymmetric because it is calculated
#' relative to the reference spectrum. Fragment matching does
#' not enforce one-to-one correspondence between fragment ions.
#'
#' The retained candidate pairs are subsequently used to establish
#' the retention-time regression model.
#'
#' @param LCal Data frame containing candidate compound pairs
#'   returned by Aligning_General_SQL().
#' @param con A DBI connection to a DynLib SQLite database.
#' @param expnr1 Identifier of the reference experiment.
#' @param expnr2 Identifier of the target experiment.
#' @param thr1 Numeric(1). Minimum fraction of reference fragment
#'   ions matched in the target spectrum, between 0 and 1.
#'   Default is 1.
#' @param thr2 Numeric(1). Minimum cosine similarity of matched
#'   fragment intensities, between 0 and 1.
#'   Default is 0.9.
#' @param IntThres Numeric(1). Minimum fragment ion intensity
#'   for spectral comparison. Default is 100.
#' @param tol Numeric(1). Absolute fragment mass matching
#'   tolerance in Da. Default is 0.01.
#' @param spectrum_type_ref Character(1) or NULL. Spectrum type
#'   used for the reference experiment.
#' @param spectrum_type_target Character(1) or NULL. Spectrum type
#'   used for the target experiment.
#'
#' @return A data frame with the same columns as LCal, containing
#'   unique candidate compound pairs satisfying both spectral
#'   similarity criteria.
#'
#' @seealso [Aligning_General_SQL()], [Aligning_Exp_SQL()],
#'   [FillAssocExp_SQL()]
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#' @export
match_FTexp_SQL <- function(
    LCal,
    con,
    expnr1,
    expnr2,
    thr1 = 1,
    thr2 = 0.9,
    IntThres = 100,
    tol = 0.01,
    spectrum_type_ref = NULL,
    spectrum_type_target = NULL
) {
  
  if (is.null(LCal) || nrow(LCal) == 0L) {
    return(LCal)
  }
  
  # Retrieve experiment polarities
  polarity_ref <- get_experiment_polarity(con, expnr1)
  polarity_target <- get_experiment_polarity(con, expnr2)
  
  if (polarity_ref != polarity_target) {
    stop("Both experiments must have the same ionization mode.")
  }
  
  # Retrieve MS2 spectra
  sp1 <- load_alignment_ms2(
    con = con,
    expnr = expnr1,
    polarity = polarity_ref,
    spectrum_type = spectrum_type_ref,
    include_intensity = TRUE,
    IntThres = IntThres
  )
  
  sp2 <- load_alignment_ms2(
    con = con,
    expnr = expnr2,
    polarity = polarity_target,
    spectrum_type = spectrum_type_target,
    include_intensity = TRUE,
    IntThres = IntThres
  )
  
  if (length(sp1) == 0L || length(sp2) == 0L) {
    warning("No MS2 spectra found in one or both experiments.")
    return(LCal[0, , drop = FALSE])
  }
  
  # Compare candidate pairs
  keep <- logical(nrow(LCal))
  
  for (i in seq_len(nrow(LCal))) {
    
    comp1 <- as.character(LCal[i, 1])
    comp2 <- as.character(LCal[i, 7])
    
    scores <- compare_alignment_spectra(
      spec1 = sp1[[comp1]],
      spec2 = sp2[[comp2]],
      tol = tol
    )
    
    keep[i] <-
      is.finite(scores["ratio"]) &&
      is.finite(scores["cosine"]) &&
      scores["ratio"] >= thr1 &&
      scores["cosine"] >= thr2
  }
  
  return(unique(LCal[keep, , drop = FALSE]))
}