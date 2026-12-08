#' Predict aligned retention times
#'
#' @description
#' Predicts target retention times from reference retention times
#' using the piecewise linear regression model returned by
#' `RegressionPie_LCalign_SQL()`.
#'
#' @param rt_ref Numeric vector of reference retention times.
#' @param rg Numeric vector of six regression parameters returned
#'   by `RegressionPie_LCalign_SQL()`.
#'
#' @return Numeric vector of predicted target retention times.
#' @noRd
predict_aligned_rt <- function(rt_ref, rg) {
  
  if (!is.numeric(rg) ||
      length(rg) != 6L ||
      any(!is.finite(rg))) {
    stop("rg must contain six finite numeric regression parameters.")
  }
  
  # Contribution of the first knot
  t1 <- if (rg[3] != 0) {
    pmax(0, rt_ref - rg[3])
  } else {
    0
  }
  
  # Contribution of the second knot
  t2 <- if (rg[5] != 0) {
    pmax(0, rt_ref - rg[5])
  } else {
    0
  }
  
  # Predict target retention times
  rt_target <- rg[1] +
    rg[2] * rt_ref +
    rg[4] * t1 +
    rg[6] * t2
  
  return(rt_target)
}