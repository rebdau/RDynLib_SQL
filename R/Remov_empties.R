#' Retain reference compounds with potential precursor mass matches
#'
#' Filters reference compounds by retaining only those for which
#' at least one target compound has a precursor m/z within the
#' specified mass tolerance.
#'
#' @param err Numeric. Absolute precursor m/z tolerance in Da.
#' @param syn.exp Data frame containing target compounds.
#' @param ft.sh Data frame containing reference compounds.
#' @param reg Numeric. Retained for compatibility with earlier
#'   versions of the function; no longer used.
#'
#' @return A filtered data frame of reference compounds,
#'   ordered by retention time.
#'
#' @noRd
Remov_empties <- function(err, syn.exp, ft.sh, reg = NULL) {
  
  n_initial <- nrow(ft.sh)
  
  # Retrieve valid target precursor masses
  target_mz <- syn.exp$mass_measured
  target_mz <- target_mz[is.finite(target_mz)]
  
  # Identify reference compounds with at least one mass match
  keep <- vapply(
    ft.sh$mass_measured,
    function(mz) {
      
      if (!is.finite(mz)) {
        return(FALSE)
      }
      
      any(
        target_mz > mz - err &
          target_mz < mz + err
      )
    },
    logical(1)
  )
  
  # Retain matching reference compounds
  ft.sh <- ft.sh[keep, , drop = FALSE]
  
  # Order by retention time
  ft.sh <- ft.sh[
    order(ft.sh$retention_time),
    ,
    drop = FALSE
  ]
  
  # Report retention statistics
  n_retained <- nrow(ft.sh)
  
  percentage <- if (n_initial > 0L) {
    100 * n_retained / n_initial
  } else {
    0
  }
  
  message(
    sprintf(
      "Precursor mass filtering: %d/%d reference compounds retained (%.1f%%).",
      n_retained,
      n_initial,
      percentage
    )
  )
  
  return(ft.sh)
}