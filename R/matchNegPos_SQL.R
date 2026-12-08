#' @title Match  MS2 spectra between the same instruments type 
#'        using SQL databases. 
#'
#' @description
#' 
#' `matchNegPos_SQL()` Removes false positive negFTm/z,posFTm/z peak pairs by 
#                      checking whether a certain percentage of the neg MS2  
#                      spectral peaks can be traced in the pos MS2 spectrum. 
#                      By default, 20% of the neg MS2 peaks are traced in the
#                      pos MS2 spectrum.
#'
#' @param LCal 
#' `data.frame` returned by `Aligning_General_SQL()` function.
#' 
#' @param FTn_con `DBIConnection`  
#'   A `DBI connection` object to the reference SQLite database.
#'
#' @param FTp_con `DBIConnection`  
#'   A `DBI connection` object to the SQLite database to align with.
#'
#' @param polarity_ftn 
#'        `Integer (0/1)` Polarity of negative FTMS or QTOF experiment.
#'        
#' @param polarity_ftp 
#'        `Integer (0/1)` Polarity of positive FTMS or QTOF experiment.
#' 
#' @param minPeaks `Numeric(1)` Minimum matching ratio (default 0.2).
#' 
#' @param fragment_resolution Character specifying fragment mass
#'   resolution: `"unit"` for nominal fragment masses or `"high"`
#'   for accurate fragment masses. Defaults to `"unit"`.
#'   
#' @return Filtered `LCal` with MS2-supported neg–pos pairs.
#'
#' @import DBI RSQLite
#' @export
matchNegPos_SQL <- function(
    LCal,
    FTn_con,
    FTp_con,
    FTn_expnr,
    FTp_expnr,
    polarity_ftn = 0,
    polarity_ftp = 1,
    minPeaks = 0.2,
    tol = 0.01,
    spectrum_type_FTn = NULL,
    spectrum_type_FTp = NULL,
    fragment_resolution = c("unit", "high")
) {
  
  fragment_resolution <- match.arg(fragment_resolution)
  
  if (is.null(LCal) || nrow(LCal) == 0) {
    return(LCal)
  }
  
  # Retrieve experiment-specific MS2 spectra
  ms2_neg <- load_alignment_ms2(
    FTn_con,
    FTn_expnr,
    polarity_ftn,
    spectrum_type_FTn
  )
  
  ms2_pos <- load_alignment_ms2(
    FTp_con,
    FTp_expnr,
    polarity_ftp,
    spectrum_type_FTp
  )
  
  if (length(ms2_neg) == 0L ||
      length(ms2_pos) == 0L) {
    
    warning("No MS2 spectra found in one or both experiments.")
    
    return(LCal[0, , drop = FALSE])
  }
  
  # Initialize vector of spectral matching ratios
  ratios <- rep(NA_real_, nrow(LCal))
  
  # Evaluate initial alignment candidates
  for (i in seq_len(nrow(LCal))) {
    
    neg_id <- as.character(LCal[i, 1])
    pos_id <- as.character(LCal[i, 7])
    
    ratios[i] <- match_neg_pos_fragments(
      neg_peaks = ms2_neg[[neg_id]],
      pos_peaks = ms2_pos[[pos_id]],
      tol = tol,
      fragment_resolution = fragment_resolution
    )
  }
  
  # Retain spectrally supported candidates
  keep <- which(
    !is.na(ratios) &
      ratios >= minPeaks
  )
  
  return(unique(LCal[keep, , drop = FALSE]))
}