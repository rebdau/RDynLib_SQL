#' Find candidate compounds for alignment
#'
#' @description
#' Identifies target compounds within specified mass and
#' retention-time tolerances after applying a mass shift
#' and a piecewise retention-time regression model.
#'
#' @param mass_ref Numeric. Measured m/z of the reference compound.
#' @param rt_ref Numeric. Retention time of the reference compound.
#' @param target A data.frame containing target compounds.
#' @param err Numeric. Absolute m/z tolerance.
#' @param lc.err Numeric. Absolute retention-time tolerance.
#' @param rg Numeric vector of six regression parameters.
#' @param mass_shift Numeric. Mass shift added to the reference
#'   m/z. Defaults to zero.
#'
#' @return A data.frame containing candidate target compounds
#'   with two additional columns: `mz_error` and `rt_error`,
#'   representing absolute deviations from the expected values.
#' @noRd
find_alignment_candidates <- function(
    mass_ref,
    rt_ref,
    target,
    err,
    lc.err,
    rg,
    mass_shift = 0
) {
  
  # Initialize empty candidate table
  candidates <- target[0, , drop = FALSE]
  candidates$mz_error <- numeric(0)
  candidates$rt_error <- numeric(0)
  
  # Skip reference compounds with missing values
  if (!is.finite(mass_ref) || !is.finite(rt_ref)) {
    return(candidates)
  }
  
  # Expected target m/z and retention time
  mass_expected <- mass_ref + mass_shift
  rt_expected <- predict_aligned_rt(rt_ref, rg)
  
  # Calculate absolute deviations
  mz_error <- abs(target$mass_measured - mass_expected)
  rt_error <- abs(target$retention_time - rt_expected)
  
  # Identify candidates within both tolerance windows
  keep <- which(
    is.finite(mz_error) &
      is.finite(rt_error) &
      mz_error < err &
      rt_error < lc.err
  )
  
  # Retrieve candidates
  candidates <- target[keep, , drop = FALSE]
  
  # Add mass and retention-time errors
  candidates$mz_error <- mz_error[keep]
  candidates$rt_error <- rt_error[keep]
  
  return(candidates)
}