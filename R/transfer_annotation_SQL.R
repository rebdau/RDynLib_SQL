#' @title Transfer annotations between aligned DynLib compounds
#'
#' @description
#' Previews or applies annotation transfers in both directions. Transferred
#' annotations are provisional.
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
#' reported. Add `annotation_status` to older databases before transferring.
#'
#' Transfer labels have the form
#' `! <source name> ! <machine> <mode> ! <experiment accession>`.
#' Available `formula`, `exactmass`, `smiles`, `composition`, `inchi`,
#' and `inchikey` values are copied to missing recipients. For provisional
#' recipients, only blank structural fields are filled.
#'
#' Confirmed transfers are recorded in `annotation_history.annotation_events`
#' as one JSON record per row, with source provenance and supporting alignment
#' fields. A different source can add evidence for an existing name without changing it.
#' Repeating the same source, recipient, and annotation label adds no event.
#'
#' @param ref_db Path to the reference SQLite file.
#' @param target_db Path to the target SQLite file.
#' @param Assoc A data frame containing experiment associations or a
#'   character string specifying the path to a tab-separated
#'   association file.
#' @return A list with `counts` for evaluated status combinations,
#'   `transfers` for eligible proposals, `conflicts` for curated
#'   disagreements, `ambiguous` for blocked proposals, and `applied`
#'   for the number of history events written.
#'   
#' @author Ahlam Mentag
#' @export
transfer_annotation_SQL <- function(ref_db, target_db, Assoc) {
  alignment <- .transfer_alignment(ref_db, target_db, Assoc)
  plan <- .transfer_run(alignment)
  result <- c(plan$result, list(applied = 0L))
  print(plan$result)
  
  if (!interactive() || !length(plan$writes)) return(result)
  
  answer <- readline("Type 'yes' to apply these transfers: ")
  if (!identical(tolower(trimws(answer)), "yes")) return(result)
  
  result$applied <- .transfer_run(alignment, previous = plan)
  result
}