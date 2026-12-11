#' Merge redundant fragment m/z values
#'
#' @param mz Numeric vector of fragment m/z values.
#' @param tol Absolute m/z tolerance for grouping fragments.
#'
#' @return Numeric vector of representative fragment m/z values.
#' @noRd
merge_fragment_mz <- function(mz, tol = 0.01) {
  
  mz <- sort(mz[is.finite(mz)])
  
  if (length(mz) <= 1L) {
    return(mz)
  }
  
  merged <- numeric()
  group <- mz[1]
  
  for (i in seq.int(2L, length(mz))) {
    
    if (mz[i] - group[1] <= tol) {
      
      group <- c(group, mz[i])
      
    } else {
      
      merged <- c(merged, mean(group))
      group <- mz[i]
    }
  }
  
  merged <- c(merged, mean(group))
  
  return(merged)
}