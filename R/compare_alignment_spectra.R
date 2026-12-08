#' Compare MS2 spectra for within-database experiment alignment
#'
#' Calculates the fraction of reference fragment ions matched
#' in a target spectrum and the cosine similarity of their
#' matched fragment intensities.
#'
#' @param spec1 Data frame containing reference fragment masses
#'   and intensities (`mz` and `intensity`).
#' @param spec2 Data frame containing target fragment masses
#'   and intensities (`mz` and `intensity`).
#' @param tol Absolute fragment m/z matching tolerance in Da.
#'
#' @return A named numeric vector containing the matching ratio
#'   (`ratio`) and cosine similarity (`cosine`). Returns NA
#'   values when spectral comparison is not possible.
#'
#' @noRd
compare_alignment_spectra <- function(
    spec1,
    spec2,
    tol = 0.01
) {
  
  result <- c(
    ratio = NA_real_,
    cosine = NA_real_
  )
  
  # Check availability of spectra
  if (is.null(spec1) || is.null(spec2)) {
    return(result)
  }
  
  # Remove invalid fragment masses and intensities
  spec1 <- spec1[
    is.finite(spec1$mz) &
      is.finite(spec1$intensity),
    ,
    drop = FALSE
  ]
  
  spec2 <- spec2[
    is.finite(spec2$mz) &
      is.finite(spec2$intensity),
    ,
    drop = FALSE
  ]
  
  # Both spectra must contain at least two fragment ions
  if (nrow(spec1) < 2L || nrow(spec2) < 2L) {
    return(result)
  }
  
  # Find closest matching target ion for each reference ion
  matches <- vapply(
    seq_len(nrow(spec1)),
    function(j) {
      
      idx <- which(
        abs(spec2$mz - spec1$mz[j]) <= tol
      )
      
      if (length(idx) == 0L) {
        return(NA_integer_)
      }
      
      idx[
        which.min(
          abs(spec2$mz[idx] - spec1$mz[j])
        )
      ]
    },
    integer(1)
  )
  
  # Fraction of reference ions matched
  common <- !is.na(matches)
  
  result["ratio"] <- sum(common) / nrow(spec1)
  
  # At least two matched ions required for cosine similarity
  if (sum(common) < 2L) {
    return(result)
  }
  
  # Intensities of matched fragment ions
  int1 <- spec1$intensity[common]
  int2 <- spec2$intensity[matches[common]]
  
  # Calculate vector norms
  norm1 <- sqrt(sum(int1^2))
  norm2 <- sqrt(sum(int2^2))
  
  if (!is.finite(norm1) ||
      !is.finite(norm2) ||
      norm1 == 0 ||
      norm2 == 0) {
    
    return(result)
  }
  
  # Calculate cosine similarity
  result["cosine"] <- sum(
    (int1 / norm1) * (int2 / norm2)
  )
  
  return(result)
}