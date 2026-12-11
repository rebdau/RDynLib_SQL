#' Filter locally aligned compounds by MS2 matching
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
#' Spectral matching is based on the fraction of reference
#' fragment ions also found in the target spectrum.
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
#'   pairs returned by [align_initial_candidates_SQL()].
#' @param ref_con A DBI connection to the reference SQLite
#'   database.
#' @param target_con A DBI connection to the target SQLite
#'   database.
#' @param ref_expnr Reference experiment identifier (`expid`).
#' @param target_expnr Target experiment identifier (`expid`).
#' @param polarity_ref `integer(1)` Reference ionization
#'   mode: 0 for negative and 1 for positive.
#' @param polarity_target `integer(1)` Target ionization
#'   mode: 0 for negative and 1 for positive.
#' @param minPeaks `numeric(1)` Minimum fraction of reference
#'   MS2 fragment ions matched in the target spectrum.
#'   Default is 0.6.
#' @param spectrum_type_ref `character(1)` Spectrum type used for
#'   ref MS2 matching. Required if the ref database contains a
#'   `spectrum_type` column; otherwise ignored.
#' @param spectrum_type_target `character(1)` Spectrum type used for
#'   target MS2 matching. Required if the target database contains a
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
#' @seealso [align_initial_candidates_SQL()],
#'   [Aligning_CrossDB_SQL()]
#'
#' @author Rebecca Dauwe, Ahlam Mentag
match_alignment_MS2 <- function(
    LCal,
    ref_con,
    target_con,
    ref_expnr,
    target_expnr,
    polarity_ref = 0,
    polarity_target = 0,
    minPeaks = 0.6,
    spectrum_type_ref = NULL,
    spectrum_type_target = NULL,
    fragment_resolution = c("unit", "high"),
    tol = 0.01
) {
  
  fragment_resolution <- match.arg(fragment_resolution)
  
  # Check candidate alignments
  if (is.null(LCal) || nrow(LCal) == 0L) {
    return(LCal)
  }
  
  # Load ref MS2 fragment ions
  ms2_ref <- load_alignment_ms2(
    con = ref_con,
    expnr = ref_expnr,
    polarity = polarity_ref,
    spectrum_type = spectrum_type_ref
  )
  
  # Load target MS2 fragment ions
  ms2_target <- load_alignment_ms2(
    con = target_con,
    expnr = target_expnr,
    polarity = polarity_target,
    spectrum_type = spectrum_type_target
  )
  
  # Check availability of spectra
  if (length(ms2_ref) == 0L ||
      length(ms2_target) == 0L) {
    
    warning("No MS2 spectra found in one or both experiments.")
    
    return(LCal[0, , drop = FALSE])
  }
  
  # Calculate spectral matching ratios
  ratios <- rep(NA_real_, nrow(LCal))
  
  for (i in seq_len(nrow(LCal))) {
    
    ref_id <- as.character(LCal[i, 1])
    target_id <- as.character(LCal[i, 7])
    
    ratios[i] <- match_alignment_fragments(
      ref_peaks = ms2_ref[[ref_id]],
      target_peaks = ms2_target[[target_id]],
      polarity_ref = polarity_ref,
      polarity_target = polarity_target,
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