#' @title Compare MS2 spectra of two compounds
#'
#' @description
#' Compares MS2 spectra associated with two compounds and computes
#' spectral similarity metrics based on shared fragment ions and
#' neutral losses.
#'
#' @details
#' The function compares one MS2 spectrum per compound. If multiple
#' spectra are available for the selected spectrum type, the spectrum
#' with the lowest spectrum_id is retained for each compound.
#' 
#' The function extracts one MS/MS spectrum (MS level 2) for each compound from
#' the \code{msms_spectrum} table and retrieves the corresponding fragment peaks
#' from the \code{msms_spectrum_peak} table.
#'
#' Fragment ions are filtered using an intensity threshold and converted to
#' relative intensities. CSPP similarity metrics are then computed using dot
#' product comparisons between shared fragment ions and shared neutral losses.
#'
#' Neutral losses are calculated as the difference between the precursor mass
#' and fragment ion mass. Only peaks exceeding the specified intensity threshold
#' are included in similarity calculations.
#'
#' @param compid1 `Integer(1)` compound identifier corresponding to the
#'   substrate (precursor) compound.
#'
#' @param compid2 `Integer(1)` compound identifier corresponding to the
#'   product compound.
#'
#' @param ms2_split List of MS2 peak data grouped by compound identifier,
#'   containing spectrum_id, mz, intensity and precursor_mz columns.
#'
#' @param IntThres `Numeric(1)` minimum fragment ion intensity threshold.
#'   Only peaks with intensity greater than or equal to this value are considered
#'   during similarity calculations. Default values typically depend on the
#'   instrument type (e.g. \code{100} for FTMS or \code{5} for QTOF data).
#'   
#' @param mz_tol Numeric. Absolute mass tolerance (Da) for matching
#'   fragment ions and neutral losses. Defaults to 0.3.
#'
#' @return A data.frame containing the compound identifiers,
#'   counts of common fragment ions and neutral losses, dot product
#'   similarity scores, and forward/reverse match ratios.
#'   Returns NULL if no valid spectral comparison is possible.
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#'
#' @export
targMS2comp_SQL <- function(compid1,
                            compid2,
                            ms2_split,
                            IntThres = 0,
                            mz_tol = 0.3) {
  
  compid1 <- as.character(compid1)
  compid2 <- as.character(compid2)
  
  ms2_sub  <- ms2_split[[compid1]]
  ms2_prod <- ms2_split[[compid2]]
  
  if (is.null(ms2_sub) || is.null(ms2_prod)) return(NULL)
  if (nrow(ms2_sub) == 0 || nrow(ms2_prod) == 0) return(NULL)
  
  required <- c("spectrum_id", "mz", "intensity", "precursor_mz")
  if (!all(required %in% names(ms2_sub)) ||
      !all(required %in% names(ms2_prod))) return(NULL)
  
  # If multiple spectra are available, retain the one
  # with the lowest spectrum_id for each compound
  ms2_sub <- ms2_sub[
    ms2_sub$spectrum_id == min(as.numeric(ms2_sub$spectrum_id)),
    , drop = FALSE
  ]
  
  ms2_prod <- ms2_prod[
    ms2_prod$spectrum_id == min(as.numeric(ms2_prod$spectrum_id)),
    , drop = FALSE
  ]
  
 
  
  precursor1 <- as.numeric(ms2_sub$precursor_mz[1])
  precursor2 <- as.numeric(ms2_prod$precursor_mz[1])
  
  if (is.na(precursor1) || is.na(precursor2)) return(NULL)
  
  # Keep only relevant columns
  ac <- ms2_sub[, c("mz", "intensity")]
  bd <- ms2_prod[, c("mz", "intensity")]
  
  # FIX: explicit column reference (avoids "closure" bug)
  ac <- ac[!is.na(ac$intensity) & ac$intensity >= IntThres, , drop = FALSE]
  bd <- bd[!is.na(bd$intensity) & bd$intensity >= IntThres, , drop = FALSE]
  
  if (nrow(ac) == 0 || nrow(bd) == 0) return(NULL)
  
  # Normalize intensities
  ac$rint <- ac$intensity / max(ac$intensity) * 100
  bd$rint <- bd$intensity / max(bd$intensity) * 100
  
  # Dot product on ions
  DotIons <- CommonDotProd(
    ac[, c("mz", "rint")],
    bd[, c("mz", "rint")],
    tol = mz_tol
  )
  
  # Loss calculation
  ac$nloss <- precursor1 - ac$mz
  bd$nloss <- precursor2 - bd$mz
  
  DotLoss <- CommonDotProd(
    ac[, c("nloss", "rint")],
    bd[, c("nloss", "rint")],
    tol = mz_tol
  )
  
  # Output
  data.frame(
    COMPID.sub  = compid1,
    COMPID.prod = compid2,
    DOT_IONS    = DotIons[[2]],
    DOT_LOSS    = DotLoss[[2]],
    COMMON_IONS = DotIons[[1]],
    COMMON_LOSS = DotLoss[[1]],
    FORW_IONS   = DotIons[[1]] / nrow(ac),
    REV_IONS    = DotIons[[1]] / nrow(bd),
    FORW_LOSS   = DotLoss[[1]] / nrow(ac),
    REV_LOSS    = DotLoss[[1]] / nrow(bd)
  )
}