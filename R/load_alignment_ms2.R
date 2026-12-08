#' Load MS2 fragment ions for an alignment experiment
#'
#' @param con A DBI connection to a DynLib database.
#' @param expnr Experiment identifier.
#' @param polarity Integer specifying spectral polarity (0 or 1).
#' @param spectrum_type Character specifying the spectrum type.
#'   May be NULL for databases without a spectrum_type column.
#'
#' @return A named list of numeric vectors containing MS2 fragment
#'   m/z values, indexed by compound_id.
#' @noRd
load_alignment_ms2 <- function(
    con,
    expnr,
    polarity,
    spectrum_type = NULL
) {
  
  has_type <- "spectrum_type" %in%
    DBI::dbListFields(con, "msms_spectrum")
  
  if (has_type && is.null(spectrum_type)) {
    stop(
      "spectrum_type must be provided for experiment ",
      expnr, "."
    )
  }
  
  query <- "
    SELECT
      s.compound_id,
      p.mz
    FROM msms_spectrum s
    JOIN msms_spectrum_peak p
      USING(spectrum_id)
    JOIN ms_compound c
      USING(compound_id)
    WHERE s.ms_level = ?
      AND s.polarity = ?
      AND c.expid = ?
  "
  
  params <- list(
    2,
    polarity,
    as.character(expnr)
  )
  
  if (has_type) {
    
    query <- paste0(
      query,
      " AND s.spectrum_type = ?"
    )
    
    params <- c(
      params,
      list(spectrum_type)
    )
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
  
  # Remove missing or invalid fragment masses
  peaks <- peaks[
    is.finite(peaks$mz),
    ,
    drop = FALSE
  ]
  
  # Group fragment ions by compound
  spectra <- split(
    peaks$mz,
    peaks$compound_id
  )
  
  return(spectra)
}