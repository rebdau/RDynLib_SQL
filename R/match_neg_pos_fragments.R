#' Compare negative and positive MS2 fragment ions
#'
#' @param neg_peaks Numeric vector of negative-mode fragment m/z values.
#' @param pos_peaks Numeric vector of positive-mode fragment m/z values.
#' @param tol Absolute m/z tolerance for fragment matching.
#' @param fragment_resolution Character specifying fragment mass
#'   resolution: `"unit"` for nominal fragment masses or `"high"`
#'   for accurate fragment masses. Defaults to `"unit"`.
#'   When comparing unit-resolution and high-resolution spectra,
#'   use `"unit"` to perform matching based on nominal fragment
#'   masses in both spectra.
#' @param merge_tol Absolute m/z tolerance for merging redundant
#'   fragment ions within each polarity.
#'
#' @return Fraction of negative-mode fragment ions matched in
#'   the positive-mode spectrum, or NA if either spectrum is empty.
#' @noRd
match_neg_pos_fragments <- function(
    neg_peaks,
    pos_peaks,
    tol = 0.01,
    fragment_resolution = c("unit", "high"),
    merge_tol = 0.01
) {
  
  fragment_resolution <- match.arg(fragment_resolution)
  
  # Convert fragment masses to nominal masses for unit-resolution matching
  if (fragment_resolution == "unit") {
    neg_peaks <- round(neg_peaks)
    pos_peaks <- round(pos_peaks)
  }
  
  mass_shift <- if (fragment_resolution == "unit") {
    2
  } else {
    2.014553
  }
  
  # Merge redundant fragment ions
  neg_peaks <- merge_fragment_mz(
    neg_peaks,
    tol = merge_tol
  )
  
  pos_peaks <- merge_fragment_mz(
    pos_peaks,
    tol = merge_tol
  )
  
  # Check spectral availability
  if (length(neg_peaks) == 0L ||
      length(pos_peaks) == 0L) {
    
    return(NA_real_)
  }
  
  # Convert positive fragment m/z to negative equivalents
  pos_peaks <- pos_peaks - mass_shift
  
  # Identify matching negative fragment ions
  matched <- vapply(
    neg_peaks,
    function(x) {
      any(abs(pos_peaks - x) <= tol)
    },
    logical(1)
  )
  
  # Fraction of negative fragments matched
  return(mean(matched))
}