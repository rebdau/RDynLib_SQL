#' Filter locally aligned FTMS and QTOF compounds by MS2 matching
#'
#' Filters candidate compound pairs obtained by initial local
#' alignment according to their MS2 fragment matching ratio.
#' Retained compound pairs can subsequently be used to establish
#' a retention-time regression model.
#'
#' @details
#' MS2 fragment masses are retrieved from the selected reference
#' and target experiments according to their ionization modes
#' and spectrum types.
#'
#' Spectral matching is based on the fraction of reference FTMS
#' fragment ions also found in the target QTOF spectrum.
#' Additional target fragment ions do not penalize the matching
#' ratio.
#'
#' When `fragment_resolution = "unit"`, fragment masses from both
#' experiments are rounded to integers and duplicates are removed.
#' This option should also be used for comparisons between unit-
#' and high-resolution fragmentation spectra.
#'
#' When `fragment_resolution = "high"`, fragment masses are
#' compared without integer rounding.
#'
#' For opposite-polarity comparisons, target fragment masses are
#' corrected by 2 Da or 2.014553 Da for unit- or high-resolution
#' matching, respectively. This correction assumes corresponding
#' singly charged protonated and deprotonated fragment ions.
#'
#' Candidate pairs without available MS2 fragment masses or with
#' a matching ratio below `minPeaks` are discarded.
#'
#' @param LCal Matrix or data.frame containing candidate compound
#'   pairs returned by [Aligning_General_SQL()].
#' @param FT_con A DBI connection to the reference FTMS SQLite
#'   database.
#' @param QTOF_con A DBI connection to the target QTOF SQLite
#'   database.
#' @param FT_expnr Reference FTMS experiment identifier (`expid`).
#' @param QTOF_expnr Target QTOF experiment identifier (`expid`).
#' @param polarity_ft `integer(1)` Reference FTMS ionization
#'   mode: 0 for negative and 1 for positive.
#' @param polarity_qtof `integer(1)` Target QTOF ionization
#'   mode: 0 for negative and 1 for positive.
#' @param minPeaks `numeric(1)` Minimum fraction of reference
#'   MS2 fragment ions matched in the target spectrum.
#'   Default is 0.6.
#' @param spectrum_type_FT `character(1)` Spectrum type used for
#'   FTMS MS2 matching. Required if the FTMS database contains a
#'   `spectrum_type` column; otherwise ignored.
#' @param spectrum_type_QTOF `character(1)` Spectrum type used for
#'   QTOF MS2 matching. Required if the QTOF database contains a
#'   `spectrum_type` column; otherwise ignored.
#' @param fragment_resolution `character(1)` Fragment mass
#'   resolution used for spectral matching: `"unit"` or `"high"`.
#'   Default is `"unit"`.
#' @param tol `numeric(1)` Absolute fragment m/z matching
#'   tolerance in Da. Default is 0.01.
#'
#' @return A filtered version of `LCal` containing unique candidate
#'   compound pairs satisfying the spectral matching criterion.
#'
#' @seealso [Aligning_General_SQL()], [Aligning_FT_QTOF_SQL()],
#'   [FillAssocFTnQTOFn_SQL()]
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#' @export
matchFTSyn_SQL <- function(
    LCal,
    FT_con,
    QTOF_con,
    FT_expnr,
    QTOF_expnr,
    polarity_ft = 0,
    polarity_qtof = 0,
    minPeaks = 0.6,
    spectrum_type_FT = NULL,
    spectrum_type_QTOF = NULL,
    fragment_resolution = c("unit", "high"),
    tol = 0.01
) {
  
  fragment_resolution <- match.arg(fragment_resolution)
  
  # Check candidate alignments
  if (is.null(LCal) || nrow(LCal) == 0L) {
    return(LCal)
  }
  
  # Load FT MS2 fragment ions
  ms2_ft <- load_alignment_ms2(
    con = FT_con,
    expnr = FT_expnr,
    polarity = polarity_ft,
    spectrum_type = spectrum_type_FT
  )
  
  # Load QTOF MS2 fragment ions
  ms2_qtof <- load_alignment_ms2(
    con = QTOF_con,
    expnr = QTOF_expnr,
    polarity = polarity_qtof,
    spectrum_type = spectrum_type_QTOF
  )
  
  # Check availability of spectra
  if (length(ms2_ft) == 0L ||
      length(ms2_qtof) == 0L) {
    
    warning("No MS2 spectra found in one or both experiments.")
    
    return(LCal[0, , drop = FALSE])
  }
  
  # Calculate spectral matching ratios
  ratios <- rep(NA_real_, nrow(LCal))
  
  for (i in seq_len(nrow(LCal))) {
    
    ft_id <- as.character(LCal[i, 1])
    qtof_id <- as.character(LCal[i, 7])
    
    ratios[i] <- match_alignment_fragments(
      ref_peaks = ms2_ft[[ft_id]],
      target_peaks = ms2_qtof[[qtof_id]],
      polarity_ref = polarity_ft,
      polarity_target = polarity_qtof,
      fragment_resolution = fragment_resolution,
      tol = tol
    )
  }
  
  # Retain candidate pairs supported by MS2 similarity
  keep <- which(
    !is.na(ratios) & ratios >= minPeaks
  )
  
  return(unique(LCal[keep, , drop = FALSE]))
}