## Helper function: calculate rounded neutral losses
neutral_loss <- function(mz_values, precursorMz) {
  
  
  
  round_perl(precursorMz- mz_values)
}

## Helper function: round the mz values depending on the resolution type chosen by the user.
round_perl <- function(number) {
  
  
  floor(number + 0.5)
}

## Helper function: remove the duplicate mz values after the rounding.
remove_duplicates <- function(mz, intensity) {
  
  
  mz <- round_perl(mz)
  
  unique_mz <- unique(mz)
  
  list(
    mz = unique_mz,
    intensity = vapply(
      unique_mz,
      function(m)
        max(intensity[mz == m], na.rm = TRUE),
      numeric(1)
    )
  )
}

#' Calculate spectral similarity using the DynLib symmetric dot product
#'
#' Calculates the weighted symmetric dot product between the matched
#' peaks of two spectra, using aligned peak matrices such as those
#' returned by dynlibmatch2_map().
#'
#' The input matrices must have the same number of rows, with
#' corresponding rows representing matched peak pairs identified
#' through common fragment m/z values or common neutral losses.
#'
#' Peak intensities are weighted according to intensity^n * mz^m.
#' Each matrix must contain the sum of squared weighted intensities
#' of the matched peaks as the attribute "wintensity_sum".
#'
#' The resulting score describes the similarity of the weighted
#' intensity distributions of the matched peaks. Unmatched peaks
#' do not contribute to the calculation and therefore do not
#' penalize the similarity score.
#'
#' A score of zero is returned if fewer than two matched peak pairs
#' are provided or if the input matrices contain missing values.
#'
#' @param x `numeric` 2-column `matrix` with the m/z and intensity values of
#'     **matched** peaks.
#'
#' @param y `numeric` 2-column `matrix` with the m/z and intensity values of
#'     **matched** peaks.
#'
#' @param n  `numeric`; exponent applied to intensities in the weighted dot-product calculation.
#'
#' @param m  `numeric`; exponent applied to m/z values in the weighted dot-product calculation.
#'
#' @return a `numeric(1)` with the similarity between the matched peaks.
#'
#' @author Ahlam Mentag
dynlib_symmetric_dotproduct <- function(x, y, n = 3, m = 0.6, ...) {
  
  if (!nrow(x) || !nrow(y))
    return(0.0)
  
  if (nrow(x) < 2 || nrow(y) < 2)
    return(0.0)
  
  if (anyNA(x) || anyNA(y))
    return(0.0)
  
  mz1 <- x[, 1]
  intensity1 <- x[, 2]
  mz2 <- y[, 1]
  intensity2 <- y[, 2]
  
  intensity1 <- (intensity1^n) * (mz1^m)
  intensity2 <- (intensity2^n) * (mz2^m)
  
  sum(intensity1 * intensity2)^2 /
    (attr(x, "wintensity_sum") * attr(y, "wintensity_sum"))
}


#' Match fragment ions and neutral losses between spectra
#'
#' Fragment m/z values are rounded to integer masses and duplicate
#' m/z values are removed by retaining the highest intensity.
#'
#' Common fragment ions are matched first, followed by common neutral
#' losses among the remaining unmatched fragment ions in both spectra.
#' Peaks already matched through their fragment m/z values are not
#' considered for neutral-loss matching.
#'
#' @return
#' A list of two aligned numeric matrices containing the m/z and
#' intensity values of the matched peaks. Each row represents a
#' matched peak pair, corresponding either to a common fragment ion
#' or to an additional common neutral loss.
#'
#' The sum of squared m/z-weighted intensities of the matched peaks
#' is stored as the attribute "wintensity_sum" of each matrix.
#'
#' Empty matrices are returned if fewer than two matched peak pairs
#' are found.

#' @author Ahlam Mentag, Rebecca Dauwe
dynlibmatch2_map <- function(
    x, y,
    xPrecursorMz, yPrecursorMz,
    n = 3, m = 0.6,
    fragments_method = c("unit.resolution", "high.resolution"),
    tolerance = 0, ppm = 0,
    ...
) {
  
  fragments_method <- match.arg(fragments_method)
  
  ## Return empty aligned matrices if one spectrum has no peaks
  if (!nrow(x) || !nrow(y)) {
    empty <- matrix(numeric(), ncol = 2, nrow = 0)
    return(list(empty, empty))
  }
  
  
  ## Clean fragment peaks
  
  cleaned1 <- remove_duplicates(
    x[, 1], x[, 2]
  )
  
  cleaned2 <- remove_duplicates(
    y[, 1], y[, 2]
  )
  
  mz1 <- cleaned1$mz
  int1 <- cleaned1$intensity
  
  mz2 <- cleaned2$mz
  int2 <- cleaned2$intensity
  
  
  ## Exact fragment matching
  
  idx2 <- match(mz1, mz2)
  valid_frag <- !is.na(idx2)
  
  matched1_frag <- cbind(
    mz = mz1[valid_frag],
    intensity = int1[valid_frag]
  )
  
  matched2_frag <- cbind(
    mz = mz2[idx2[valid_frag]],
    intensity = int2[idx2[valid_frag]]
  )
  
  
  ## Neutral loss matching
  
  remaining1 <- !valid_frag
  used2 <- rep(FALSE, length(mz2))
  used2[idx2[valid_frag]] <- TRUE
  remaining2 <- !used2
  
  matched1_nl <- NULL
  matched2_nl <- NULL
  
  if (any(remaining1) && any(remaining2)) {
    
    nl1 <- neutral_loss(
      mz1[remaining1],
      xPrecursorMz
    )
    
    nl2 <- neutral_loss(
      mz2[remaining2],
      yPrecursorMz
    )
    
    idx_nl2 <- match(nl1, nl2)
    valid_nl <- which(!is.na(idx_nl2))
    
    if (length(valid_nl) > 0) {
      
      matched1_nl <- cbind(
        mz = mz1[remaining1][valid_nl],
        intensity = int1[remaining1][valid_nl]
      )
      
      matched2_nl <- cbind(
        mz = mz2[remaining2][idx_nl2[valid_nl]],
        intensity = int2[remaining2][idx_nl2[valid_nl]]
      )
    }
  }
  
  
  ## Combine matched peaks
  
  
  if (length(matched1_frag) == 0) {
    matched1 <- matrix(numeric(), ncol = 2, nrow = 0)
    matched2 <- matrix(numeric(), ncol = 2, nrow = 0)
  } else {
    matched1 <- matched1_frag
    matched2 <- matched2_frag
  }
  
  if (!is.null(matched1_nl)) {
    matched1 <- rbind(matched1, matched1_nl)
    matched2 <- rbind(matched2, matched2_nl)
  }
  
  
  ## Ensure matrix format
  if (nrow(matched1) == 0) {
    empty <- matrix(numeric(), ncol = 2, nrow = 0)
    attr(empty, "wintensity_sum") <- 0
    
    return(list(empty, empty))
  }
  
  
  attr(matched1, "wintensity_sum") <-
    sum(((matched1[,2]^n) * (matched1[,1]^m))^2)
  
  attr(matched2, "wintensity_sum") <-
    sum(((matched2[,2]^n) * (matched2[,1]^m))^2)
  
  if (nrow(matched1) < 2) {
    empty <- matrix(numeric(), ncol = 2, nrow = 0)
    attr(empty, "wintensity_sum") <- 0
    return(list(empty, empty))
  }
  
  return(list(matched1, matched2))
}