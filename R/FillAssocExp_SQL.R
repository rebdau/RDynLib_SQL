#' @title Associate compounds between experiments in a DynLib database
#'
#' @description
#' Identifies and records associations between compounds from two experiments
#' stored in the same DynLib SQL database. For each compound in the reference
#' experiment, candidate compounds from the target experiment are searched
#' based on measured mass and retention-time criteria using
#' `Find_pos_compound()`. Retained associations are added to an association
#' table together with the corresponding database information.
#'
#' @param con A DBI connection to the DynLib SQLite database containing the
#'   reference and target experiments.
#' @param Assoc An optional data frame containing existing compound
#'   associations. If `NULL`, a new association table is initialized.
#' @param ref_expnr Integer. Experiment identifier (`expid`) of the reference
#'   experiment.
#' @param target_expnr Integer. Experiment identifier (`expid`) of the target
#'   experiment.
#' @param rg Numeric. Retention-time range parameter passed to
#'   `Find_pos_compound()`.
#' @param lc.err Numeric. Retention-time tolerance used for matching compounds
#'   between experiments.
#' @param err Numeric. Mass tolerance used for matching compounds between
#'   experiments.
#'
#' @return A `data.frame` containing existing and newly identified compound
#'   associations with the following columns:
#' - `ref_compound_accession`: Reference compound accession.
#' - `ref_experiment_accession`: Reference experiment accession.
#' - `ref_instrument`: Reference instrument.
#' - `ref_mode`: Reference ionization mode.
#' - `target_compound_accession`: Target compound accession.
#' - `target_experiment_accession`: Target experiment accession.
#' - `target_instrument`: Target instrument.
#' - `target_mode`: Target ionization mode.
#'
#' Associations are based on persistent accession numbers rather than
#' database-specific identifiers or filenames. They remain valid after
#' database merging or renaming, provided that accession numbers are
#' preserved.
#'
#' New associations are added only if the corresponding combination of
#' reference and target compound and experiment accessions is not already
#' present in the association table.
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#'
#' @export
FillAssocExp_SQL <- function(
    con,
    Assoc = NULL,
    ref_expnr,
    target_expnr,
    rg,
    lc.err,
    err
) {
  
  # Initialize or validate association table
  Assoc <- load_assoc(Assoc)$Assoc_df
  
  # Extract compounds from both experiments
  ref.exp <- load_alignment_compounds(con, ref_expnr)
  target.exp <- load_alignment_compounds(con, target_expnr)
  
  
  if (nrow(ref.exp) == 0 || nrow(target.exp) == 0) {
    warning("One or both experiments contain no compounds.")
    return(Assoc)
  }
  
  
  # Order by measured mass
  ref.o <- ref.exp[
    order(ref.exp$mass_measured),
    ,
    drop = FALSE
  ]
  
  target.o <- target.exp[
    order(target.exp$mass_measured),
    ,
    drop = FALSE
  ]
  
  
  
  # Search target compound for each reference compound
  for (i in seq_len(nrow(ref.o))) {
    
    mass.ref <- ref.o$mass_measured[i]
    time.ref <- ref.o$retention_time[i]

    
    pres <- Find_pos_compound(
      mass.ref,
      time.ref,
      target.o,
      err,
      lc.err,
      rg
    )
    
    
    if (is.null(pres) || nrow(pres) == 0) {
      next
    }
    
    if (ncol(pres) < 3) {
      next
    }
    
    
    # Retrieve reference and target compound metadata
    ref <- ref.o[i, , drop = FALSE]
    
    target <- target.o[
      target.o$compound_id == pres[1, 3],
      , drop = FALSE
    ]
    
    # Construct and add association
    new_row <- create_assoc_row(ref, target)
    
    Assoc <- add_assoc_row(Assoc, new_row)
  }
  
  
  # Remove duplicated associations
  Assoc <- unique(Assoc)
  
  
  return(Assoc)
}