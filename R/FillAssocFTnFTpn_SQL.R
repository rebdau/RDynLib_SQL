#' Associate compounds between negative and positive ionization modes
#'
#' Identifies associations between compounds detected in negative and
#' positive ionization modes based on precursor m/z, aligned retention
#' times and MS2 fragment matching.
#'
#' @param FTn_con DBI connection to the negative-mode DynLib database.
#' @param FTp_con DBI connection to the positive-mode DynLib database.
#' @param Assoc Existing association data.frame or NULL. If NULL,
#'   an empty association table is initialized.
#' @param FTn_expnr Identifier of the negative-mode experiment.
#' @param FTp_expnr Identifier of the positive-mode experiment.
#' @param cutoff Numeric. Minimum reference retention time considered
#'   for compound association. Defaults to 1.
#' @param rg Numeric vector of six parameters describing the
#'   piecewise linear retention-time regression model, as returned
#'   by `RegressionPie_LCalign_SQL()`.
#' @param lc.err Numeric. Maximum absolute deviation from the
#'   predicted target retention time.
#' @param err Numeric. Maximum absolute precursor m/z deviation
#'   in Da after correction for the difference between ionization modes.
#' @param minIon Numeric between 0 and 1. Minimum proportion of
#'   negative-mode fragment ions matched in the positive-mode
#'   spectrum required to retain a candidate association.
#' @param polarity_ftn Numeric. Polarity identifier used to retrieve
#'   negative-mode MS2 spectra. Defaults to 0.
#' @param polarity_ftp Numeric. Polarity identifier used to retrieve
#'   positive-mode MS2 spectra. Defaults to 1.
#' @param spectrum_type_FTn Character or NULL. Spectrum type used
#'   for MS2 fragment retrieval in the negative-mode experiment.
#' @param spectrum_type_FTp Character or NULL. Spectrum type used
#'   for MS2 fragment retrieval in the positive-mode experiment.
#' @param fragment_resolution Character specifying fragment mass
#'   resolution: `"unit"` for nominal fragment masses or `"high"`
#'   for accurate fragment masses. Defaults to `"unit"`.
#'   When comparing unit-resolution and high-resolution spectra,
#'   use `"unit"` to perform matching based on nominal fragment
#'   masses in both spectra.
#' @param tol Numeric. Absolute fragment m/z matching tolerance
#'   in Da. Defaults to 0.01.
#'
#' @details
#' Candidate positive-mode compounds are identified for each
#' negative-mode reference compound based on precursor m/z and
#' predicted retention time.
#'
#' Precursor m/z values are corrected using a mass difference of
#' 2.014553 Da, assuming singly charged deprotonated and protonated
#' molecules (`[M-H]-` and `[M+H]+`, respectively).
#'
#' Target retention times are predicted using the complete piecewise
#' linear regression model, including up to two breakpoints.
#'
#' MS2 fragment matching is performed using a mass shift of 2 Da
#' for nominal fragment masses or 2.014553 Da for accurate fragment
#' masses. In unit-resolution mode, fragment m/z values from both
#' spectra are rounded to nominal masses before comparison.
#'
#' The spectral matching ratio is calculated as the proportion of
#' negative-mode fragment ions having a corresponding fragment ion
#' in the positive-mode spectrum after mass-shift correction.
#' Candidates without usable MS2 fragment data or with a matching
#' ratio below `minIon` are excluded.
#'
#' Validated candidates are ranked according to:
#' \enumerate{
#'   \item Increasing absolute retention-time deviation.
#'   \item Decreasing spectral matching ratio.
#'   \item Increasing absolute precursor m/z deviation.
#' }
#'
#' Only the highest-ranked candidate is retained for each reference
#' compound during the current alignment. Multiple reference compounds
#' may be associated with the same target compound.
#'
#' @return A `data.frame` containing existing and newly identified
#'   compound associations with the following columns:
#' \describe{
#'   \item{ref_compound_accession}{Reference compound accession.}
#'   \item{ref_experiment_accession}{Reference experiment accession.}
#'   \item{ref_instrument}{Reference instrument.}
#'   \item{ref_mode}{Reference ionization mode.}
#'   \item{target_compound_accession}{Target compound accession.}
#'   \item{target_experiment_accession}{Target experiment accession.}
#'   \item{target_instrument}{Target instrument.}
#'   \item{target_mode}{Target ionization mode.}
#' }
#'
#' Associations are based on persistent accession numbers rather
#' than database-specific identifiers or filenames. They remain valid
#' after database merging or renaming, provided that accession
#' numbers are preserved.
#'
#' New associations are added only if the corresponding combination
#' of reference and target compound and experiment accessions is not
#' already present in the association table.
#'
#' @seealso [Aligning_FTn_FTp_SQL()]
#' 
#' @author Rebecca Dauwe, Ahlam Mentag
#'
#' @export
FillAssocFTnFTpn_SQL <- function(
    FTn_con,
    FTp_con,
    Assoc = NULL,
    FTn_expnr,
    FTp_expnr,
    cutoff = 1,
    rg,
    lc.err,
    err,
    minIon,
    polarity_ftn = 0,
    polarity_ftp = 1,
    spectrum_type_FTn = NULL,
    spectrum_type_FTp = NULL,
    fragment_resolution = c("unit", "high"),
    tol = 0.01
) {
  
  fragment_resolution <- match.arg(fragment_resolution)
  
  # Load association table
  Assoc <- load_assoc(Assoc)$Assoc_df
  
  # Load compounds and experiment metadata
  ftn.exp <- load_alignment_compounds(
    FTn_con, FTn_expnr
  )
  
  ftp.exp <- load_alignment_compounds(
    FTp_con, FTp_expnr
  )
  
  if (nrow(ftn.exp) == 0L || nrow(ftp.exp) == 0L) {
    warning("Empty compound tables.")
    return(Assoc)
  }
  
  # Load MS2 fragment ions
  ms2_neg <- load_alignment_ms2(
    FTn_con,
    FTn_expnr,
    polarity_ftn,
    spectrum_type_FTn
  )
  
  ms2_pos <- load_alignment_ms2(
    FTp_con,
    FTp_expnr,
    polarity_ftp,
    spectrum_type_FTp
  )
  
  # Loop over negative-mode compounds
  for (i in seq_len(nrow(ftn.exp))) {
    
    ref <- ftn.exp[i, , drop = FALSE]
    
    # Skip compounds below the retention-time cutoff
    if (is.na(ref$retention_time) ||
        ref$retention_time < cutoff) {
      next
    }
    
    # Retrieve reference MS2 fragment ions
    neg_peaks <- ms2_neg[[as.character(ref$compound_id)]]
    
    if (length(neg_peaks) == 0L) {
      next
    }
    
    # Find candidates based on precursor m/z and aligned RT
    candidates <- find_alignment_candidates(
      mass_ref = ref$mass_measured,
      rt_ref = ref$retention_time,
      target = ftp.exp,
      err = err,
      lc.err = lc.err,
      rg = rg,
      mass_shift = 2.014553
    )
    
    if (nrow(candidates) == 0L) {
      next
    }
    
    # Calculate spectral matching ratios
    candidates$matching_ratio <- vapply(
      candidates$compound_id,
      function(id) {
        
        match_neg_pos_fragments(
          neg_peaks = neg_peaks,
          pos_peaks = ms2_pos[[as.character(id)]],
          tol = tol,
          fragment_resolution = fragment_resolution
        )
      },
      numeric(1)
    )
    
    # Retain spectrally validated candidates
    candidates <- candidates[
      which(
        !is.na(candidates$matching_ratio) &
          candidates$matching_ratio >= minIon
      ),
      ,
      drop = FALSE
    ]
    
    if (nrow(candidates) == 0L) {
      next
    }
    
    # Rank validated candidates
    candidates <- candidates[
      order(
        candidates$rt_error,
        -candidates$matching_ratio,
        candidates$mz_error
      ),
      ,
      drop = FALSE
    ]
    
    # Select the best candidate
    target <- candidates[1, , drop = FALSE]
    
    # Create and add association
    new_row <- create_assoc_row(ref, target)
    
    Assoc <- add_assoc_row(Assoc, new_row)
  }
  
  return(Assoc)
}