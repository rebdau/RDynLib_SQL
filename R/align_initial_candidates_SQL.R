#' Perform initial local alignment between LC-MS experiments
#'
#' Performs initial local retention-time alignment between two
#' LC-MS experiments stored in the same or different SQLite
#' databases. Experiments may have been acquired in the same
#' or opposite ionization modes.
#'
#' @details
#' Compounds associated with fragmentation spectra are retrieved
#' from the selected reference and target experiments.
#' Compounds with non-finite precursor masses or retention times
#' are excluded.
#'
#' Reference compounds are ordered by retention time and filtered
#' to retain only compounds having at least one potential target
#' precursor mass match within the specified mass tolerance.
#'
#' Local alignment is performed using sliding windows of neighboring
#' reference compounds. For each window, candidate compound pairs
#' are selected by minimizing the variability of their
#' retention-time differences.
#'
#' For experiments acquired in opposite ionization modes, target
#' precursor masses are corrected by approximately 2.014553 Da
#' before mass matching. The direction of the correction depends
#' on the reference and target ionization modes.
#'
#' This correction assumes corresponding singly charged protonated
#' and deprotonated ions. Original target precursor masses are
#' restored in the returned alignment matrix.
#'
#' This function does not perform MS2 fragment matching or
#' retention-time regression. These operations are performed
#' in subsequent alignment steps.
#'
#' @param ref_con A DBI connection to the reference SQLite database.
#' @param target_con A DBI connection to the target SQLite database.
#' @param ref_expnr Reference experiment identifier (`expid`).
#' @param target_expnr Target experiment identifier (`expid`).
#' @param err `numeric(1)` Absolute precursor m/z matching
#'   tolerance in Da.
#' @param t.ini `integer(1)` Number of neighboring reference
#'   compounds considered in each local alignment window.
#'
#' @return A matrix containing locally aligned candidate compound
#'   pairs with the following seven columns, in order:
#'
#' 1. Reference compound identifier.
#' 2. Reference retention time.
#' 3. Reference precursor m/z.
#' 4. Target retention time.
#' 5. Target precursor m/z.
#' 6. Retention-time difference (reference minus target).
#' 7. Target compound identifier.
#'
#' A compound pair may occur multiple times if selected in
#' successive local alignment windows.
#'
#' @seealso [Aligning_CrossDB_SQL()], [Aligning_Exp_SQL()]
#'
#' @importFrom DBI dbGetQuery
#'
#' @author Rebecca Dauwe, Ahlam Mentag
align_initial_candidates_SQL <- function(
    ref_con,
    target_con,
    ref_expnr,
    target_expnr,
    err,
    t.ini
) {
  
  # Retrieve experiment polarities
  polarity_ref <- get_experiment_polarity(
    ref_con, ref_expnr
  )
  
  polarity_target <- get_experiment_polarity(
    target_con, target_expnr
  )
  
  # SQL query for compounds with fragmentation spectra
  query <- "
    SELECT
      c.retention_time,
      c.mass_measured,
      c.compound_id,
      c.expid,
      c.name,
      c.smiles,
      c.nodename
    FROM ms_compound c
    WHERE c.expid = ?
      AND EXISTS (
        SELECT 1
        FROM msms_spectrum p
        WHERE p.compound_id = c.compound_id
      )
  "
  
  # Load reference compounds
  ref.exp <- DBI::dbGetQuery(
    ref_con,
    query,
    params = list(as.character(ref_expnr))
  )
  
  # Load target compounds
  target.exp <- DBI::dbGetQuery(
    target_con,
    query,
    params = list(as.character(target_expnr))
  )
  
  # Remove compounds with invalid mass or retention time
  ref.exp <- ref.exp[
    is.finite(ref.exp$mass_measured) &
      is.finite(ref.exp$retention_time),
    ,
    drop = FALSE
  ]
  
  target.exp <- target.exp[
    is.finite(target.exp$mass_measured) &
      is.finite(target.exp$retention_time),
    ,
    drop = FALSE
  ]
  
  # Check availability of compounds
  if (nrow(ref.exp) < 2L ||
      nrow(target.exp) == 0L) {
    
    stop("Insufficient compounds for local alignment.")
  }
  
  # Order reference compounds by retention time
  ref.exp.o <- ref.exp[
    order(ref.exp$retention_time),
    ,
    drop = FALSE
  ]
  
  # Determine central compound
  reg <- nrow(ref.exp.o)
  
  if (reg %% 2 != 0) {
    reg <- reg - 1
  }
  
  COMPID <- ref.exp.o[reg / 2, "compound_id"]
  
  # Construct local shortlist
  ref.sh <- Make_loc_shortlist(
    COMPID, reg, ref.exp
  )
  
  # Calculate precursor mass difference between polarities
  mass_shift <- (polarity_target - polarity_ref) * 2.014553
  
  # Convert target precursor masses to reference polarity
  target.exp$mass_measured <-
    target.exp$mass_measured - mass_shift
  
  # Remove reference compounds without candidate matches
  ref.sh <- Remov_empties(
    err, target.exp, ref.sh, reg
  )
  
  if (nrow(ref.sh) < t.ini) {
    stop(
      "Only ", nrow(ref.sh),
      " reference compounds remain after precursor mass filtering, ",
      "but t.ini = ", t.ini, "."
    )
  }
  
  # Perform local alignment
  LCal <- LCalign(
    err, t.ini, target.exp, ref.sh
  )
  
  # Restore original target precursor masses
  if (!is.null(LCal) &&
      nrow(LCal) > 0L &&
      mass_shift != 0) {
    
    LCal[, 5] <- as.numeric(LCal[, 5]) + mass_shift
  }
  
  return(LCal)
}