#' Establish final compound associations between aligned experiments
#'
#' Establishes compound associations between two experiments
#' stored in the same DynLib SQLite database and acquired in the
#' same ionization mode, using a previously fitted piecewise
#' retention-time regression model.
#'
#' @details
#' For each reference compound, candidate target compounds are
#' identified based on precursor mass agreement and predicted
#' retention time. No precursor mass shift is applied.
#'
#' Candidate MS2 spectra are compared using the fraction of
#' matched reference fragment ions and the cosine similarity
#' of matched fragment intensities. Only fragment ions satisfying
#' the minimum intensity threshold are considered.
#' At least two matched fragment ions are required.
#'
#' Candidates satisfying both spectral matching thresholds are
#' ranked according to the following criteria, in order of priority:
#'
#' 1. Smallest retention-time prediction error.
#' 2. Highest cosine similarity.
#' 3. Highest fragment matching ratio.
#' 4. Smallest precursor mass error.
#'
#' The best candidate is selected for each reference compound.
#' Several reference compounds may be associated with the same
#' target compound.
#'
#' Associations are stored using persistent compound and experiment
#' accessions. Existing associations are preserved. Duplicate
#' associations are identified using the combination of reference
#' and target compound and experiment accessions.
#'
#' @param con A DBI connection to a DynLib SQLite database.
#' @param Assoc NULL, an existing association data frame, or a
#'   path to a tab-delimited association file.
#' @param ref_expnr Identifier of the reference experiment.
#' @param target_expnr Identifier of the target experiment.
#' @param rg Numeric vector of length six containing the
#'   coefficients and breakpoints of the piecewise retention-time
#'   regression model, as returned by RegressionPie_LCalign_SQL().
#' @param lc.err Numeric(1). Maximum absolute retention-time
#'   prediction error, in minutes.
#' @param err Numeric(1). Absolute precursor mass tolerance in Da.
#' @param thr1 Numeric(1). Minimum fraction of reference fragment
#'   ions matched in the target spectrum, between 0 and 1.
#'   Default is 1.
#' @param thr2 Numeric(1). Minimum cosine similarity of matched
#'   fragment intensities, between 0 and 1.
#'   Default is 0.9.
#' @param IntThres Numeric(1). Minimum fragment ion intensity
#'   for spectral comparison. Default is 100.
#' @param tol Numeric(1). Absolute fragment mass matching
#'   tolerance in Da. Default is 0.01.
#' @param spectrum_type_ref Character(1) or NULL. Spectrum type
#'   used for the reference experiment.
#' @param spectrum_type_target Character(1) or NULL. Spectrum type
#'   used for the target experiment.
#'
#' @return A data frame containing existing and newly established
#'   associations, with the following columns:
#' \describe{
#'   \item{ref_compound_accession}{Reference compound accession.}
#'   \item{ref_experiment_accession}{Reference experiment accession.}
#'   \item{ref_instrument}{Reference instrument type.}
#'   \item{ref_mode}{Reference ionization mode.}
#'   \item{target_compound_accession}{Target compound accession.}
#'   \item{target_experiment_accession}{Target experiment accession.}
#'   \item{target_instrument}{Target instrument type.}
#'   \item{target_mode}{Target ionization mode.}
#' }
#'
#' @seealso [Aligning_Exp_SQL()], [match_FTexp_SQL()],
#'   [RegressionPie_LCalign_SQL()]
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#' @export
FillAssocExp_SQL <- function(
    con,
    Assoc = NULL,
    ref_expnr,
    target_expnr,
    rg,
    lc.err,
    err,
    thr1 = 1,
    thr2 = 0.9,
    IntThres = 100,
    tol = 0.01,
    spectrum_type_ref = NULL,
    spectrum_type_target = NULL
) {
  
  Assoc <- load_assoc(Assoc)$Assoc_df
  
  # Retrieve experiment polarities
  polarity_ref <- get_experiment_polarity(con, ref_expnr)
  polarity_target <- get_experiment_polarity(con, target_expnr)
  
  if (polarity_ref != polarity_target) {
    stop("Both experiments must have the same ionization mode.")
  }
  
  # Retrieve compound data
  ref.exp <- load_alignment_compounds(con, ref_expnr)
  target.exp <- load_alignment_compounds(con, target_expnr)
  
  if (nrow(ref.exp) == 0L || nrow(target.exp) == 0L) {
    warning("One or both experiments contain no compounds.")
    return(Assoc)
  }
  
  # Retrieve MS2 spectra with fragment intensities
  ms2_ref <- load_alignment_ms2(
    con = con,
    expnr = ref_expnr,
    polarity = polarity_ref,
    spectrum_type = spectrum_type_ref,
    include_intensity = TRUE,
    IntThres = IntThres
  )
  
  ms2_target <- load_alignment_ms2(
    con = con,
    expnr = target_expnr,
    polarity = polarity_target,
    spectrum_type = spectrum_type_target,
    include_intensity = TRUE,
    IntThres = IntThres
  )
  
  if (length(ms2_ref) == 0L || length(ms2_target) == 0L) {
    warning("No MS2 spectra found in one or both experiments.")
    return(Assoc)
  }
  
  # Iterate over reference compounds
  for (i in seq_len(nrow(ref.exp))) {
    
    ref <- ref.exp[i, , drop = FALSE]
    
    spec1 <- ms2_ref[[as.character(ref$compound_id)]]
    
    if (is.null(spec1) || nrow(spec1) < 2L) {
      next
    }
    
    # Identify candidates based on precursor mass
    # and predicted retention time
    candidates <- find_alignment_candidates(
      mass_ref = ref$mass_measured,
      rt_ref = ref$retention_time,
      target = target.exp,
      err = err,
      lc.err = lc.err,
      rg = rg,
      mass_shift = 0
    )
    
    if (nrow(candidates) == 0L) {
      next
    }
    
    # Compare candidate MS2 spectra
    scores <- vapply(
      candidates$compound_id,
      function(id) {
        
        compare_alignment_spectra(
          spec1 = spec1,
          spec2 = ms2_target[[as.character(id)]],
          tol = tol
        )
      },
      FUN.VALUE = c(
        ratio = NA_real_,
        cosine = NA_real_
      )
    )
    
    candidates$matching_ratio <- scores["ratio", ]
    candidates$cosine <- scores["cosine", ]
    
    # Retain candidates satisfying both spectral criteria
    candidates <- candidates[
      which(
        is.finite(candidates$matching_ratio) &
          is.finite(candidates$cosine) &
          candidates$matching_ratio >= thr1 &
          candidates$cosine >= thr2
      ),
      ,
      drop = FALSE
    ]
    
    if (nrow(candidates) == 0L) {
      next
    }
    
    # Rank accepted candidates
    candidates <- candidates[
      order(
        candidates$rt_error,
        -candidates$cosine,
        -candidates$matching_ratio,
        candidates$mz_error
      ),
      ,
      drop = FALSE
    ]
    
    # Select the best candidate
    target <- candidates[1, , drop = FALSE]
    
    # Create and store accession-based association
    new_row <- create_assoc_row(ref, target)
    
    Assoc <- add_assoc_row(Assoc, new_row)
  }
  
  return(Assoc)
}