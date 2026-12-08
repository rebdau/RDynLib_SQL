#' Identify final compound associations between FTMS and QTOF experiments
#'
#' Identifies compound associations between FTMS and QTOF experiments
#' based on precursor mass matching, predicted retention times and
#' MS2 fragment matching. Validated candidate associations are added
#' to an accession-based association table.
#'
#' @details
#' For each reference FTMS compound, candidate target compounds
#' are selected based on precursor mass and retention-time tolerances.
#' Expected target retention times are calculated using the
#' previously established piecewise regression model.
#'
#' Candidate compounds are filtered according to the fraction of
#' reference MS2 fragment ions matched in the target spectrum.
#' Fragment masses are compared at unit or high resolution.
#'
#' For opposite-polarity comparisons, precursor and fragment masses
#' are corrected assuming corresponding singly charged protonated
#' and deprotonated ions.
#'
#' Candidates satisfying all matching criteria are ranked by
#' increasing retention-time error, decreasing spectral matching
#' ratio and increasing precursor mass error.
#'
#' Only the highest-ranked target candidate is selected for each
#' reference compound. Multiple reference compounds may be
#' associated with the same target compound.
#'
#' @param FT_con A DBI connection to the reference FTMS SQLite
#'   database.
#' @param QTOF_con A DBI connection to the target QTOF SQLite
#'   database.
#' @param Assoc A data.frame containing existing compound
#'   associations, NULL, or a path to a tab-delimited association
#'   file.
#' @param FT_expnr Reference FTMS experiment identifier (`expid`).
#' @param QTOF_expnr Target QTOF experiment identifier (`expid`).
#' @param cutoff `numeric(1)` Minimum reference retention time
#'   considered for final compound association.
#' @param rg `numeric(6)` Parameters of the piecewise
#'   retention-time regression model.
#' @param lc.err `numeric(1)` Maximum absolute retention-time
#'   deviation from the predicted target retention time.
#' @param err `numeric(1)` Absolute precursor m/z matching
#'   tolerance in Da.
#' @param minIon `numeric(1)` Minimum fraction of reference MS2
#'   fragment ions matched in the target spectrum.
#'   Default is 0.02.
#' @param polarity_ft `integer(1)` Reference FTMS ionization
#'   mode: 0 for negative and 1 for positive.
#' @param polarity_qtof `integer(1)` Target QTOF ionization
#'   mode: 0 for negative and 1 for positive.
#' @param spectrum_type_FT `character(1)` Spectrum type used for
#'   FTMS MS2 matching. Required if the FTMS database contains a
#'   `spectrum_type` column; otherwise ignored.
#' @param spectrum_type_QTOF `character(1)` Spectrum type used for
#'   QTOF MS2 matching. Required if the QTOF database contains a
#'   `spectrum_type` column; otherwise ignored.
#' @param fragment_resolution `character(1)` Fragment mass
#'   resolution used for spectral matching: `"unit"` or `"high"`.
#'   Default is `"unit"`.
#' @param tol `numeric(1)` Absolute fragment m/z matching
#'   tolerance in Da. Default is 0.01.
#'
#' @return A data.frame containing existing and newly identified
#'   compound associations with the following columns:
#'
#' - `ref_compound_accession`: Reference compound accession.
#' - `ref_experiment_accession`: Reference experiment accession.
#' - `ref_instrument`: Reference instrument.
#' - `ref_mode`: Reference ionization mode.
#' - `target_compound_accession`: Target compound accession.
#' - `target_experiment_accession`: Target experiment accession.
#' - `target_instrument`: Target instrument.
#' - `target_mode`: Target ionization mode.
#'
#' Associations are based on persistent accession numbers rather
#' than database-specific identifiers or filenames. They remain
#' valid after database merging or renaming, provided that accession
#' numbers are preserved.
#'
#' New associations are added only if the corresponding combination
#' of reference and target compound and experiment accessions is
#' not already present. Existing associations are not replaced.
#'
#' @seealso [Aligning_FT_QTOF_SQL()]
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#' @export

FillAssocFTnQTOFn_SQL <- function(
    FT_con,
    QTOF_con,
    Assoc,
    FT_expnr,
    QTOF_expnr,
    cutoff,
    rg,
    lc.err,
    err,
    minIon = 0.02,
    polarity_ft = 0,
    polarity_qtof = 0,
    spectrum_type_FT = NULL,
    spectrum_type_QTOF = NULL,
    fragment_resolution = c("unit", "high"),
    tol = 0.01
) {
  
  fragment_resolution <- match.arg(fragment_resolution)
  
  # Initialize or validate association table
  Assoc <- load_assoc(Assoc)$Assoc_df
  
  # Load compounds
  ft.exp <- load_alignment_compounds(
    FT_con, FT_expnr
  )
  
  syn.exp <- load_alignment_compounds(
    QTOF_con, QTOF_expnr
  )
  
  if (nrow(ft.exp) == 0L ||
      nrow(syn.exp) == 0L) {
    
    warning("One or both experiments contain no compounds.")
    
    return(Assoc)
  }
  
  # Load MS2 fragment ions
  ms2_ft <- load_alignment_ms2(
    con = FT_con,
    expnr = FT_expnr,
    polarity = polarity_ft,
    spectrum_type = spectrum_type_FT
  )
  
  ms2_qtof <- load_alignment_ms2(
    con = QTOF_con,
    expnr = QTOF_expnr,
    polarity = polarity_qtof,
    spectrum_type = spectrum_type_QTOF
  )
  
  # Check availability of spectra
  if (length(ms2_ft) == 0L ||
      length(ms2_qtof) == 0L) {
    
    warning("No MS2 spectra found in one or both experiments.")
    
    return(Assoc)
  }
  
  # Precursor mass correction for ionization mode
  mass_shift <- (polarity_qtof - polarity_ft) * 2.014553
  
  # Loop over reference FT compounds
  for (i in seq_len(nrow(ft.exp))) {
    
    ref <- ft.exp[i, , drop = FALSE]
    
    # Exclude compounds below retention time cutoff
    if (is.na(ref$retention_time) ||
        ref$retention_time < cutoff) {
      next
    }
    
    # Retrieve reference fragment ions
    ref_peaks <- ms2_ft[[as.character(ref$compound_id)]]
    
    if (length(ref_peaks) == 0L) {
      next
    }
    
    # Select candidates based on precursor mass
    # and predicted retention time
    candidates <- find_alignment_candidates(
      mass_ref = ref$mass_measured,
      rt_ref = ref$retention_time,
      target = syn.exp,
      err = err,
      lc.err = lc.err,
      rg = rg,
      mass_shift = mass_shift
    )
    
    if (nrow(candidates) == 0L) {
      next
    }
    
    # Calculate spectral matching ratios
    candidates$matching_ratio <- vapply(
      candidates$compound_id,
      function(id) {
        
        match_alignment_fragments(
          ref_peaks = ref_peaks,
          target_peaks = ms2_qtof[[as.character(id)]],
          polarity_ref = polarity_ft,
          polarity_target = polarity_qtof,
          fragment_resolution = fragment_resolution,
          tol = tol
        )
      },
      numeric(1)
    )
    
    # Retain candidates supported by MS2 similarity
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
    
    # Rank candidates
    candidates <- candidates[
      order(
        candidates$rt_error,
        -candidates$matching_ratio,
        candidates$mz_error
      ),
      ,
      drop = FALSE
    ]
    
    # Select best candidate
    target <- candidates[1, , drop = FALSE]
    
    # Create and store association
    new_row <- create_assoc_row(ref, target)
    
    Assoc <- add_assoc_row(Assoc, new_row)
  }
  
  return(Assoc)
}