#' Load MS2 fragment data for experiment alignment
#'
#' @param con A DBI connection to a SQLite database.
#' @param expnr Experiment identifier.
#' @param polarity Ionization mode: 0 for negative and 1 for positive.
#' @param spectrum_type Spectrum type to retrieve.
#' @param include_intensity Logical. Whether to return fragment
#'   intensities in addition to fragment masses.
#' @param IntThres Minimum fragment intensity when
#'   include_intensity is TRUE.
#'
#' @return A list indexed by compound identifiers, containing
#'   fragment m/z vectors or data frames with m/z and intensity.
#'
#' @noRd
load_alignment_ms2 <- function(
    con,
    expnr,
    polarity,
    spectrum_type = NULL,
    include_intensity = FALSE,
    IntThres = 0
) {
  
  has_type <- "spectrum_type" %in%
    DBI::dbListFields(con, "msms_spectrum")
  
  if (has_type && is.null(spectrum_type)) {
    stop(
      "spectrum_type must be provided for experiment ",
      expnr, "."
    )
  }
  
  # Select fragment data
  columns <- if (include_intensity) {
    "s.compound_id, p.mz, p.intensity"
  } else {
    "s.compound_id, p.mz"
  }
  
  query <- paste0(
    "SELECT ", columns, "
     FROM msms_spectrum s
     JOIN msms_spectrum_peak p USING(spectrum_id)
     JOIN ms_compound c USING(compound_id)
     WHERE s.ms_level = ?
       AND s.polarity = ?
       AND c.expid = ?"
  )
  
  params <- list(
    2,
    polarity,
    as.character(expnr)
  )
  
  # Spectrum type filtering
  if (has_type) {
    
    query <- paste0(
      query,
      " AND s.spectrum_type = ?"
    )
    
    params <- c(params, list(spectrum_type))
  }
  
  query <- paste0(
    query,
    " ORDER BY s.compound_id, p.mz"
  )
  
  peaks <- DBI::dbGetQuery(
    con,
    query,
    params = params
  )
  
  # Remove invalid fragment masses
  peaks <- peaks[
    is.finite(peaks$mz),
    ,
    drop = FALSE
  ]
  
  # Return spectra with intensities
  if (include_intensity) {
    
    peaks <- peaks[
      is.finite(peaks$intensity) &
        peaks$intensity >= IntThres,
      ,
      drop = FALSE
    ]
    
    return(
      split(
        peaks[, c("mz", "intensity"), drop = FALSE],
        peaks$compound_id
      )
    )
  }
  
  # Return fragment mass vectors
  return(
    split(peaks$mz, peaks$compound_id)
  )
}