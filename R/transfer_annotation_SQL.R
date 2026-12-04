#' @title Transfer annotations between aligned DynLib compounds
#'
#' @description
#' Previews or applies annotation transfers in both directions. Transferred
#' annotations are provisional.
#'
#' @param sqlite_dir Directory containing the SQLite databases.
#' @param assoc_path Path to the tab-separated alignment file. Required columns
#'   are `ref_compid`, `target_compid`, `ref_database`, and `target_database`.
#'   Use one reference and one target database per file. Both may be the
#'   same file. Optional `ref_expid` and `target_expid` values are verified
#'   against `ms_compound`. Source metadata come from `experiment`.
#'
#' @details
#' The function displays the preview before any database changes. If eligible
#' transfers exist in an interactive session, type `yes` to apply them.
#' Any other response returns the preview without writing. Non-interactive
#' sessions return the preview without prompting or writing.
#'
#' A provisional or curated source can name a missing recipient or append
#' a label to a provisional recipient. Curated recipients are preserved.
#' Competing proposals and conflicting structural values are skipped and
#' reported. For databases without `annotation_status`, blank names and
#' missing-value placeholders are classified as missing, names starting
#' with `!` as provisional, and other names as curated. A confirmed transfer
#' saves these inferred statuses.
#'
#' Transfer labels have the form
#' `! <source name> ! <machine> <mode> ! <experiment accession>`.
#' Available `formula`, `exactmass`, `smiles`, `composition`, `inchi`,
#' and `inchikey` values are copied to missing recipients. For provisional
#' recipients, only blank structural fields are filled.
#'
#' Confirmed transfers are recorded in `annotation_history.annotation_events`
#' with source provenance and supporting alignment fields. Each event is a
#' JSON line. Repeated runs skip transfers that would make no change.
#'
#' @return A list with `counts` for evaluated status combinations,
#'   `transfers` for eligible proposals, `conflicts` for curated
#'   disagreements, `ambiguous` for blocked proposals, and `applied`
#'   for the number of transfers written.
#'   
#' @author Ahlam Mentag
#' 
#' @export
transfer_annotation_SQL <- function(sqlite_dir, assoc_path) {
  alignment <- .transfer_alignment(sqlite_dir, assoc_path)
  plan <- .transfer_run(alignment)
  result <- c(plan$result, list(applied = 0L))
  print(plan$result)
  
  if (!interactive() || !length(plan$writes)) return(result)
  
  answer <- readline("Type 'yes' to apply these transfers: ")
  if (!identical(tolower(trimws(answer)), "yes")) return(result)
  
  result$applied <- .transfer_run(alignment, previous = plan)
  result
}