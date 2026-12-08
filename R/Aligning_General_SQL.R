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
#' @param FT_con A DBI connection to the reference SQLite database.
#' @param QTOF_con A DBI connection to the target SQLite database.
#' @param FT_expnr Reference experiment identifier (`expid`).
#' @param QTOF_expnr Target experiment identifier (`expid`).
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
#' @seealso [Aligning_FT_QTOF_SQL()], [Aligning_FTn_FTp_SQL()],
#'   [Aligning_Exp_SQL()]
#'
#' @importFrom DBI dbGetQuery
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#' @export
Aligning_General_SQL <- function(
    FT_con,
    QTOF_con,
    FT_expnr,
    QTOF_expnr,
    err,
    t.ini
) {
  
  # Retrieve experiment polarities
  polarity_ft <- get_experiment_polarity(
    FT_con, FT_expnr
  )
  
  polarity_qtof <- get_experiment_polarity(
    QTOF_con, QTOF_expnr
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
  ft.exp <- DBI::dbGetQuery(
    FT_con,
    query,
    params = list(as.character(FT_expnr))
  )
  
  # Load target compounds
  syn.exp <- DBI::dbGetQuery(
    QTOF_con,
    query,
    params = list(as.character(QTOF_expnr))
  )
  
  # Remove compounds with invalid mass or retention time
  ft.exp <- ft.exp[
    is.finite(ft.exp$mass_measured) &
      is.finite(ft.exp$retention_time),
    ,
    drop = FALSE
  ]
  
  syn.exp <- syn.exp[
    is.finite(syn.exp$mass_measured) &
      is.finite(syn.exp$retention_time),
    ,
    drop = FALSE
  ]
  
  # Check availability of compounds
  if (nrow(ft.exp) < 2L ||
      nrow(syn.exp) == 0L) {
    
    stop("Insufficient compounds for local alignment.")
  }
  
  # Order reference compounds by retention time
  ft.exp.o <- ft.exp[
    order(ft.exp$retention_time),
    ,
    drop = FALSE
  ]
  
  # Determine central compound
  reg <- nrow(ft.exp.o)
  
  if (reg %% 2 != 0) {
    reg <- reg - 1
  }
  
  COMPID <- ft.exp.o[reg / 2, "compound_id"]
  
  # Construct local shortlist
  ft.sh <- Make_loc_shortlist(
    COMPID, reg, ft.exp
  )
  
  # Calculate precursor mass difference between polarities
  mass_shift <- (polarity_qtof - polarity_ft) * 2.014553
  
  # Convert target precursor masses to reference polarity
  syn.exp$mass_measured <-
    syn.exp$mass_measured - mass_shift
  
  # Remove reference compounds without candidate matches
  ft.sh <- Remov_empties(
    err, syn.exp, ft.sh, reg
  )
  
  if (nrow(ft.sh) < t.ini) {
    stop(
      "Only ", nrow(ft.sh),
      " reference compounds remain after precursor mass filtering, ",
      "but t.ini = ", t.ini, "."
    )
  }
  
  # Perform local alignment
  LCal <- LCalign(
    err, t.ini, syn.exp, ft.sh
  )
  
  # Restore original target precursor masses
  if (!is.null(LCal) &&
      nrow(LCal) > 0L &&
      mass_shift != 0) {
    
    LCal[, 5] <- as.numeric(LCal[, 5]) + mass_shift
  }
  
  return(LCal)
}