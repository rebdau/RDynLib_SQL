#' @title generating compound pairs with their associated similarity metrics.
#' 
#' @description
#' allCSPP_SQL() connects to a SQLite database, retrieves CSPP-based 
#' relationships between compounds for a given experiment (exp.id), parses 
#' pairwise similarity information from the gnps_add table, filters the results 
#' using defined thresholds (thr1, thr2, thr3).
#' 
#' @param sql_path 'character(1)' path to the sqlite database.
#' 
#' @param exp.id 'number(1)' experiment to use for network generation.
#' 
#' @param nr_col number of columns in the compound_add table.
#' 
#' @param thr1 'number(1)' minimum number of product ions (varying between 0 
#' and 1) of one CID spectrum that can be traced in another CID spectrum,
#' set on 1 by default.
#' 
#' @param thr2 'number(1)' dot product threshold for the common ions 
#' between two CID spectra, set on 0.9 by default.
#' 
#' @param thr3 'number(1)' average of the dot products obtained for the common 
#' product ions and the common neutral losses, by default set on 0.4.
#' 
#' @returns a data frame of compound pairs with their associated CSPP similarity
#'          metrics.
#'          
#' @import DBI
#' @import RSQLite
#' 
#' @author Ahlam Mentag
#' 
#' @export
allCSPP_SQL <- function(sql_path,
                        exp.id,
                        nr_col = NULL,
                        thr1 = 0,
                        thr2 = 0,
                        thr3 = 0) {
  con <- DBI::dbConnect(RSQLite::SQLite(), sql_path)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  compounds <- DBI::dbGetQuery(
    con,
    "SELECT compound_id FROM ms_compound WHERE expid = ?",
    params = list(exp.id)
  )
  
  if (nrow(compounds) == 0L) {
    return(data.frame())
  }
  
  comp_ids <- as.character(compounds$compound_id)
  compound_add <- data.table::as.data.table(
    DBI::dbReadTable(con, "compound_add")
  )
  compound_add <- compound_add[as.character(compound_id) %in% comp_ids]
  
  cols <- setdiff(names(compound_add), "compound_id")
  res_list <- list()
  k <- 1L
  
  for (i in seq_len(nrow(compound_add))) {
    sub_id <- compound_add$compound_id[i]
    
    for (col in cols) {
      cell <- compound_add[[col]][i]
      if (is.na(cell) || !nzchar(cell)) {
        next
      }
      
      entries <- strsplit(cell, "|", fixed = TRUE)[[1L]]
      
      for (entry in trimws(entries)) {
        parts <- strsplit(entry, "!!", fixed = TRUE)[[1L]]
        if (length(parts) < 3L) {
          next
        }
        
        metrics <- strsplit(parts[2L], "!", fixed = TRUE)[[1L]]
        if (length(metrics) < 3L) {
          next
        }
        
    
        metrics <- as.numeric(metrics)
        
        res_list[[k]] <- data.table::data.table(
          compid.sub = as.integer(sub_id),
          compid.prod = as.integer(parts[3L]),
          conv.type = col,
          matched_fragments_count = metrics[1L],
          mean_fragment_coverage = metrics[2L],
          score = metrics[3L],
          fragment_score = metrics[4L],
          neutral_loss_score = metrics[5L],
          substrate_fragment_coverage = metrics[6L],
          product_fragment_coverage = metrics[7L],
          substrate_neutral_loss_coverage = metrics[8L],
          product_neutral_loss_coverage = metrics[9L],
          mz_diff = metrics[10L]
        )
        
        k <- k + 1L
      }
    }
  }
  
  if (length(res_list) == 0L) {
    return(data.frame())
  }
  
  res <- data.table::rbindlist(res_list)
  
  res <- res[
    matched_fragments_count >= thr1 &
      mean_fragment_coverage >= thr2 &
      score >= thr3
  ]
  
  data.table::setorder(res, compid.sub)
  res
}