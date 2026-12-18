#' @title Transfer annotations between aligned DynLib compounds
#'
#' @description
#' Previews or applies annotation transfers between aligned compounds
#' in both directions. Transferred annotations are provisional.
#'
#' @details
#' Before modifying the databases, the function displays a summary of
#' evaluated annotation status combinations, proposed actions, conflicting
#' annotations, and ambiguous proposals.
#'
#' If eligible transfers exist in an interactive session, the user is
#' prompted to confirm the proposed actions. Typing \code{yes} applies
#' the transfers. Any other response returns the preview without modifying
#' the databases.
#'
#' Non-interactive sessions return the preview without prompting or writing.
#'
#' A provisional or curated source can annotate a missing recipient or
#' replace a provisional annotation, provided that the transfer satisfies
#' the name comparison, annotation history, and structural consistency
#' checks. Curated recipients are always preserved.
#'
#' Compound names are normalized for comparison using
#' \code{.transfer_label_key()}. Numerical annotation prefixes,
#' alignment-based provenance wrappers, structural confidence codes
#' (ID, AN, KA, PU), and the information following these codes are ignored.
#' The original annotation expressions are preserved in the database.
#'
#' Previously recorded normalized compound names are not transferred again
#' to the same recipient, regardless of source provenance or annotation type,
#' when present in the retrieved annotation history.
#'
#' Competing proposals and conflicting structural values are skipped and
#' reported. Older databases must contain the \code{annotation_status}
#' column before transferring annotations.
#'
#' Transfer labels have the form:
#' \code{! <source name> ! <machine> <mode> ! <experiment accession>}.
#'
#' Available \code{formula}, \code{exactmass}, \code{smiles},
#' \code{composition}, \code{inchi}, and \code{inchikey} values are
#' copied to missing recipients. For provisional recipients, only
#' missing structural fields are filled.
#'
#' Confirmed transfers are recorded as individual rows in
#' \code{annotation_history}, with
#' \code{annotation_type = "alignment_based transfer"}.
#' Each row records previous and new names and statuses, together with
#' the source database, experiment accession, and compound accession.
#'
#' Compound updates and annotation history inserts are performed within
#' the same transaction. The transfer plan is revalidated before writing
#' to ensure that the reviewed data have not changed.
#'
#' @param ref_db Path to the reference SQLite database.
#' @param target_db Path to the target SQLite database.
#' @param Assoc A data frame containing experiment associations or a
#'   character string specifying the path to a tab-separated
#'   association file.
#'
#' @return A list containing:
#' \describe{
#'   \item{counts}{Number of evaluated annotation status combinations.}
#'   \item{transfers}{Detailed eligible annotation transfer proposals.}
#'   \item{conflicts}{Conflicting curated annotations.}
#'   \item{ambiguous}{Blocked or competing annotation proposals.}
#'   \item{applied}{Number of annotation history events committed.}
#' }
#'
#' @author Ahlam Mentag
#' @export
transfer_annotation_SQL <- function(ref_db, target_db, Assoc) {
  
  # Read and validate the alignment.
  alignment <- .transfer_alignment(ref_db, target_db, Assoc)
  
  # Prepare the annotation transfer plan without modifying the databases.
  plan <- .transfer_run(alignment)
  
  result <- c(plan$result, list(applied = 0L))
  
  # Summary of evaluated annotation status combinations
  
  status_summary <- plan$result$counts
  
  transfer_rules <- c(
    missing_source = "No",
    provisional_to_missing = "Yes",
    curated_to_missing = "Yes",
    provisional_to_provisional = "Conditional",
    curated_to_provisional = "Yes",
    provisional_to_curated = "No",
    curated_to_curated = "No"
  )
  
  status_summary$`Transfer permitted?` <- unname(
    transfer_rules[as.character(status_summary$category)]
  )
  
  names(status_summary)[1L] <- "Category"
  
  cat("\nEvaluated annotation status combinations\n")
  cat("----------------------------------------\n")
  
  print(
    status_summary,
    row.names = FALSE,
    right = FALSE
  )
  
  # Summary of proposed actions
  
  action_levels <- c(
    "Replace missing name",
    "Replace provisional annotation",
    "Record corroborating evidence",
    "Fill missing structure and record corroborating evidence"
  )
  
  proposed_reasons <- as.character(
    plan$result$transfers$reason
  )
  
  # Include any additional action types introduced in future versions.
  action_levels <- unique(
    c(action_levels, proposed_reasons)
  )
  
  action_counts <- table(
    factor(
      proposed_reasons,
      levels = action_levels
    )
  )
  
  action_summary <- data.frame(
    Action = names(action_counts),
    n = as.integer(action_counts),
    stringsAsFactors = FALSE
  )
  
  cat("\nSummary of proposed actions\n")
  cat("---------------------------\n")
  
  print(
    action_summary,
    row.names = FALSE,
    right = FALSE
  )
  
  # Summary of conflicts and ambiguous proposals
  
  cat(
    "\nTotal proposed actions:",
    nrow(plan$result$transfers),
    "\n"
  )
  
  cat(
    "Conflicting annotations:",
    nrow(plan$result$conflicts),
    "\n"
  )
  
  cat(
    "Ambiguous proposals:",
    nrow(plan$result$ambiguous),
    "\n"
  )
  
  # Handle cases without eligible transfers
  
  if (!length(plan$writes)) {
    cat("\nNo eligible annotation transfers were found.\n")
    cat("The databases have not been modified.\n")
    
    return(result)
  }
  
  # Handle non-interactive sessions
  
  if (!interactive()) {
    cat("\nNon-interactive session: returning the preview only.\n")
    cat("The databases have not been modified.\n")
    
    return(result)
  }
  
  # Request user confirmation
  
  cat(
    "\nType 'yes' to apply the proposed annotation transfers",
    "and record any eligible corroborating evidence.\n"
  )
  
  cat(
    "\nType 'no' to return the results without modifying",
    "the databases.\n"
  )
  
  cat(
    "The returned object can be inspected to review the detailed",
    "proposals, conflicts and ambiguous annotations.\n\n"
  )
  
  answer <- readline(
    "Apply the proposed actions (yes/no)? "
  )
  
  if (!identical(tolower(trimws(answer)), "yes")) {
    
    cat("\nAnnotation transfer cancelled.\n")
    cat("The databases have not been modified.\n")
    
    return(result)
  }
  
  #Apply the reviewed annotation transfer plan
  
  result$applied <- .transfer_run(
    alignment,
    previous = plan
  )
  
  cat("\nAnnotation transfer completed successfully.\n")
  
  cat(
    "Annotation history events recorded:",
    result$applied,
    "\n"
  )
  
  result
}