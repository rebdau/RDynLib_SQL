#' @title generating compound pairs with their associated similarity metrics.
#' 
#' @description
#' allGNPS_SQL() connects to a SQLite database, retrieves GNPS-based 
#' relationships between compounds for a given experiment (exp.id), parses 
#' pairwise similarity information from the gnps_add table, filters the results 
#' using defined thresholds (thr1, thr2, thr3).
#' 
#' @param sql_path 'character(1)' path to the sqlite database.
#' 
#' @param exp.id 'number(1)' experiment to use for network generation.
#' 
#' @param nr_col number of columns in the gnps_add table.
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
#' @returns a data frame of compound pairs with their associated GNPS similarity
#'          metrics.
#'          
#' @import DBI
#' @import RSQLite
#' 
#' @author Ahlam Mentag
#' 
#' @export
allGNPS_SQL <- function(sql_path,
                        exp.id,
                        nr_col = 6,
                        thr1 = 1,
                        thr2 = 0.9,
                        thr3 = 0.4) {
  con <- DBI::dbConnect(RSQLite::SQLite(), sql_path)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  empty <- data.frame(
    compid.sub = integer(),
    compid.prod = integer(),
    mass.diff = numeric(),
    ions.prod = integer(),
    ave.common = numeric(),
    ave.dot = numeric(),
    matched_fragments_count = integer(),
    fragment_score = numeric(),
    neutral_loss_score = numeric(),
    substrate_fragment_coverage = numeric(),
    product_fragment_coverage = numeric(),
    substrate_neutral_loss_coverage = numeric(),
    product_neutral_loss_coverage = numeric()
  )
  
  if (!DBI::dbExistsTable(con, "gnps_add")) {
    return(empty)
  }
  
  compounds <- DBI::dbGetQuery(
    con,
    "SELECT compound_id FROM ms_compound WHERE expid = ?",
    params = list(exp.id)
  )
  
  gnps_add <- DBI::dbReadTable(con, "gnps_add")
  gnps_add <- gnps_add[
    gnps_add$compound_id %in% compounds$compound_id, , drop = FALSE
  ]
  
  if (is.null(nr_col)) {
    nr_col <- ncol(gnps_add)
  }
  
  slot_names <- intersect(
    paste0("GNPS_", seq_len(5L)),
    head(names(gnps_add), nr_col)
  )
  
  rows <- list()
  
  for (i in seq_len(nrow(gnps_add))) {
    for (slot in slot_names) {
      cell <- gnps_add[[slot]][i]
      if (is.na(cell) || !nzchar(cell)) {
        next
      }
      
      parts <- strsplit(cell, "!!", fixed = TRUE)[[1L]]
      if (length(parts) < 3L) {
        next
      }
      
      fields <- strsplit(parts[2L], "!", fixed = TRUE)[[1L]]
      legacy <- length(fields) == 4L
      if (!legacy && length(fields) != 11L) {
        next
      }
      
      product_id <- as.integer(fields[4L])
      if (is.na(product_id)) {
        next
      }
      
      if (legacy) {
        forward <- as.numeric(fields[2L])
        reverse <- as.numeric(fields[3L])
        mean_coverage <- round((forward + reverse) / 2, 3)
        score <- NA_real_
      } else {
        forward <- as.numeric(fields[8L])
        reverse <- as.numeric(fields[9L])
        mean_coverage <- as.numeric(fields[2L])
        score <- as.numeric(fields[3L])
      }
      
      rows[[length(rows) + 1L]] <- data.frame(
        compid.sub = as.integer(gnps_add$compound_id[i]),
        compid.prod = product_id,
        mass.diff = as.numeric(parts[3L]),
        ions.prod = as.integer(fields[1L]),
        ave.common = mean_coverage,
        ave.dot = score,
        matched_fragments_count = as.integer(fields[5L]),
        fragment_score = as.numeric(fields[6L]),
        neutral_loss_score = as.numeric(fields[7L]),
        substrate_fragment_coverage = forward,
        product_fragment_coverage = reverse,
        substrate_neutral_loss_coverage = as.numeric(fields[10L]),
        product_neutral_loss_coverage = as.numeric(fields[11L])
      )
    }
  }
  
  if (length(rows) == 0L) {
    return(empty)
  }
  
  edges <- do.call(rbind, rows)
  
  keep <- with(
    edges,
    ions.prod > thr1 & ave.common > thr2 & ave.dot > thr3
  )
  edges <- edges[which(keep), , drop = FALSE]
  
  edges[order(edges$compid.sub), , drop = FALSE]
}