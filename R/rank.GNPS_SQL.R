#' @title Rank GNPS-like MS/MS relationships and update a GNPS annotation table.
#'
#' @description
#' Ranks GNPS-like spectral relationships using the sum of the
#' fragment ion and neutral loss dot product similarity scores,
#' each weighted by the corresponding number of matched peaks.
#' The five highest-ranking relationships are retained per
#' query compound and stored together with their similarity
#' metrics and observed m/z differences.
#' 
#' @param gnps.df Data frame containing GNPS-style MS/MS comparison results.
#'   Expected to include columns for compound IDs, ion counts, dot products,
#'   and forward/reverse similarity metrics.
#'   
#' @param gnps_add Data frame representing the GNPS annotation table to be
#'   updated. Must contain a \code{compound_id} column and sufficient columns
#'   to store ranked GNPS annotations.
#'   
#' @param inp.x Data frame of compounds containing at least \code{compound_id}
#'   and \code{mass_measured}.
#'
#' @return
#' A data frame corresponding to the updated GNPS annotation table.
#'
#' @author Rebecca Dauwe, Ahlam Mentag

rank.GNPS_SQL <- function(gnps.df, gnps_add, inp.x) {
  gnps.df$scor <- gnps.df$COMMON_IONS * gnps.df$DOT_IONS +
    gnps.df$COMMON_LOSS * gnps.df$DOT_LOSS
  
  gnps.df <- gnps.df[order(gnps.df$scor, decreasing = TRUE), , drop = FALSE]
  
  mass_by_id <- setNames(inp.x$mass_measured, as.character(inp.x$compound_id))
  
  for (k in seq_len(min(5L, nrow(gnps.df)))) {
    hit <- gnps.df[k, , drop = FALSE]
    sub_id <- as.character(hit$COMPID.sub)
    prod_id <- as.character(hit$COMPID.prod)
    row_idx <- match(sub_id, as.character(gnps_add$compound_id))
    
    if (is.na(row_idx)) {
      next
    }
    
    mean_fragment_coverage <- round(
      (hit$FORW_IONS + hit$REV_IONS) / 2, 3
    )
    score <- round((hit$DOT_IONS + hit$DOT_LOSS) / 2, 3)
    mz_diff <- round(abs(mass_by_id[prod_id] - mass_by_id[sub_id]), 3)
    
    fields <- c(
      hit$COMMON_LOSS,
      mean_fragment_coverage,
      score,
      prod_id,
      hit$COMMON_IONS,
      hit$DOT_IONS,
      hit$DOT_LOSS,
      hit$FORW_IONS,
      hit$REV_IONS,
      hit$FORW_LOSS,
      hit$REV_LOSS
    )
    
    gnps_add[[paste0("GNPS_", k)]][row_idx] <- paste0(
      "GNPS!!", paste(fields, collapse = "!"), "!!", mz_diff
    )
  }
  
  gnps_add
}