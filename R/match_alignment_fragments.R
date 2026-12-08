#' Calculate fragment matching ratio between aligned compounds
#'
#' @noRd
match_alignment_fragments <- function(
    ref_peaks,
    target_peaks,
    polarity_ref = 0,
    polarity_target = 0,
    fragment_resolution = c("unit", "high"),
    tol = 0.01,
    merge_tol = 0.01
) {
  
  fragment_resolution <- match.arg(fragment_resolution)
  
  # Remove non-finite fragment masses
  ref_peaks <- ref_peaks[is.finite(ref_peaks)]
  target_peaks <- target_peaks[is.finite(target_peaks)]
  
  if (length(ref_peaks) == 0L ||
      length(target_peaks) == 0L) {
    return(NA_real_)
  }
  
  # Determine mass difference between ionization modes
  proton_difference <- if (fragment_resolution == "unit") {
    2
  } else {
    2.014553
  }
  
  mass_shift <- (polarity_ref - polarity_target) *
    proton_difference
  
  # Prepare fragment masses
  if (fragment_resolution == "unit") {
    
    ref_peaks <- unique(round(ref_peaks))
    target_peaks <- unique(round(target_peaks))
    
  } else {
    
    ref_peaks <- merge_fragment_mz(
      ref_peaks, tol = merge_tol
    )
    
    target_peaks <- merge_fragment_mz(
      target_peaks, tol = merge_tol
    )
  }
  
  # Correct target fragment masses for ionization mode
  target_peaks <- target_peaks + mass_shift
  
  # Identify matching reference fragment ions
  matched <- vapply(
    ref_peaks,
    function(x) any(abs(target_peaks - x) <= tol),
    logical(1)
  )
  
  # Fraction of reference fragments found in target
  return(mean(matched))
}