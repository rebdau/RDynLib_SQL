#' @title Plot retention time alignment
#'
#' @description
#' Helper function that visualizes the retention time alignment
#' between reference and target experiments using a previously
#' fitted piecewise regression model. The retention times are
#' displayed as a scatter plot, together with the fitted regression
#' curve and the corresponding regression equation.
#'
#' @param LCal A matrix or data frame containing the LC alignment
#'   results. The second column contains reference retention times
#'   and the fourth column contains target retention times.
#' @param rg A numeric vector containing the parameters of the
#'   piecewise retention time regression model.
#' @param main Character string specifying the plot title.
#' @param xlab Character string specifying the reference axis label.
#' @param ylab Character string specifying the target axis label.
#'
#' @return Called for its side effect of generating a retention
#'   time alignment plot.
#'
#' @noRd
PlotPie_LCalign <- function(
    LCal,
    rg,
    main = "Retention time alignment",
    xlab = "Reference retention time (min)",
    ylab = "Target retention time (min)"
) {
  
  rt_ref <- as.numeric(LCal[, 2])
  rt_target <- as.numeric(LCal[, 4])
  
  plot(
    rt_ref, rt_target,
    xlab = xlab,
    ylab = ylab,
    mgp = c(2, 0.5, 0),
    col = 5,
    cex.axis = 0.8
  )
  
  # Generate reference retention times for the regression curve
  x.p <- seq(
    min(rt_ref),
    max(rt_ref),
    length.out = 1000
  )
  
  # Calculate piecewise regression terms
  t1.p <- if (rg[3] != 0) pmax(0, x.p - rg[3]) else 0
  t2.p <- if (rg[5] != 0) pmax(0, x.p - rg[5]) else 0
  
  # Predict target retention times
  y.p <- rg[1] + rg[2] * x.p +
    rg[4] * t1.p + rg[6] * t2.p
  
  lines(x.p, y.p)
  
  # Construct regression equation
  pst <- paste0(
    "RTtarget = ", round(rg[1], 2),
    sprintf(" %+.2f RTref", rg[2])
  )
  
  if (rg[3] != 0) {
    pst <- paste0(
      pst,
      sprintf(" %+.2f max(0, RTref - %.2f)", rg[4], rg[3])
    )
  }
  
  if (rg[5] != 0) {
    pst <- paste0(
      pst,
      sprintf(" %+.2f max(0, RTref - %.2f)", rg[6], rg[5])
    )
  }
  title(
    main = main,
    sub = pst,
    cex.main = 1,
    cex.sub = 0.8
  )
}