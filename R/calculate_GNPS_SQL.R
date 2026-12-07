#' @title Convert and rank GNPS-like MS/MS relationships and store results
#'  in SQLite
#'
#' @description
#' 
#' This function iterates the GNPS-like feature pair generation procedure over
#' all compound_id belonging to an experiment. the features (cfr. compound_id)   
#' are first sorted with increasing retention times. 
#' For each feature, CID spectral similarities are computed with all features 
#' that elute later. Only those feature pairs for which the CID spectral
#' similarity passes certain thresholds (thr1, thr2 and thr3) are retained. 
#' Subsequently, for a particular feature, all generated feature pairs are
#' ranked, via the rank.GNPS() function.
#'
#' @param sql_path `Character(1)` string giving the path to the SQLite database.
#' 
#' @param expid Integer. Experiment ID used to select compounds from the database.
#' 
#' @param spectrum_type `Character(1)` string giving the spectrum type to use,
#'  if NULL then the parameter is not taking into account.
#' 
#' @param peakwidth `Numeric(1)` half of the retention time window that is 
#' defined for the CSPP ‘substrate’ feature allowing
#' a minimum retention time difference with the CSPP ‘product’ feature,
#' by default set on \code{0.2}. 
#' 
#' @param mzerr `Numeric(1)` mass tolerance (in Da) used to match precursor and
#'   product ions. Default it is configured for ftms data
#'   \code{0.01}, for qtof data the user could set it to \code{0.015}.
#' 
#' @param min minimum absolute intensity of product ion to be withheld for CID 
#' spectral matching, by default \code{5} for QTOF, but the user can set it to
#'  \code{100} for FTMS spectra.
#'  
#' @param adduct Numeric or NULL. Mass difference used to exclude
#'   potential buffer-related adduct relationships. Defaults to NULL,
#'   in which case no adduct exclusion is applied.
#'  
#' @param thr1 average of the number of common ions and the number of common 
#' losses, set on \code{3} by default.
#' 
#' @param thr2 ratio of thr1 to the number of product ions in the CID spectrum 
#' of the feature in the feature pair having the lowest number of product ions,
#' by default set on \code{0.1}.
#' 
#' @param thr3 average of the dot products obtained for the common product ions 
#' and the common neutral losses, by default set on \code{0.4}.
#' 
#' @param IntThres Numeric intensity threshold applied to MS/MS fragment ions
#'   before similarity calculations. Default it is configured for ftms data
#'   \code{100}, for qtof data the user could set it to \code{5}.
#'    
#' @return
#' Invisibly returns a data frame corresponding to the updated GNPS SQL table
#' for the processed experiment.
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#' 
#' @export
calculate_GNPS_SQL <- function(sql_path, expid,
                               peakwidth = 0.2,
                               mzerr = 0.015,
                               min = 5,
                               adduct = NULL,
                               thr1 = 3,
                               thr2 = 0.1,
                               thr3 = 0.4,
                               spectrum_type = NULL,
                               IntThres = 5) {
  con <- DBI::dbConnect(RSQLite::SQLite(), sql_path)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  DBI::dbExecute(con, "PRAGMA foreign_keys = ON")
  
  inp.x <- DBI::dbGetQuery(
    con,
    "SELECT CAST(compound_id AS TEXT) AS compound_id,
            mass_measured, retention_time
     FROM ms_compound
     WHERE expid = ?",
    params = list(expid)
  )
  
  if (nrow(inp.x) == 0L) {
    stop("No compounds found for expid = ", expid)
  }
  
  inp.x$mass_measured <- as.numeric(inp.x$mass_measured)
  inp.x$retention_time <- as.numeric(inp.x$retention_time)
  inp.x <- inp.x[order(inp.x$retention_time), , drop = FALSE]
  
  spectrum_sql <- "
    SELECT s.spectrum_id,
           CAST(c.compound_id AS TEXT) AS compound_id,
           s.precursor_mz, p.mz, p.intensity
    FROM msms_spectrum AS s
    INNER JOIN ms_compound AS c ON c.compound_id = s.compound_id
    INNER JOIN msms_spectrum_peak AS p ON p.spectrum_id = s.spectrum_id
    WHERE s.ms_level = 2 AND c.expid = ? AND p.intensity >= ?
  "
  spectrum_params <- list(expid, IntThres)
  
  if (!is.null(spectrum_type)) {
    spectrum_sql <- paste0(spectrum_sql, " AND s.spectrum_type = ?")
    spectrum_params <- c(spectrum_params, list(spectrum_type))
  }
  
  ms2_df <- DBI::dbGetQuery(con, spectrum_sql, params = spectrum_params)
  
  if (nrow(ms2_df) == 0L) {
    if (is.null(spectrum_type)) {
      warning("No MS2 peaks found at the requested intensity threshold.")
    } else {
      warning("No MS2 peaks found for spectrum_type = ", spectrum_type)
    }
    return(NULL)
  }
  
  ms2_df$mz <- as.numeric(ms2_df$mz)
  ms2_df$intensity <- as.numeric(ms2_df$intensity)
  ms2_df$precursor_mz <- as.numeric(ms2_df$precursor_mz)
  ms2_df <- ms2_df[!is.na(ms2_df$intensity), , drop = FALSE]
  
  if (nrow(ms2_df) == 0L) {
    warning("No valid MS2 peaks remaining.")
    return(NULL)
  }
  
  ms2_split <- split(ms2_df, ms2_df$compound_id)
  gnps_slots <- paste0("GNPS_", seq_len(5L))
  
  quote_id <- function(x) as.character(DBI::dbQuoteIdentifier(con, x))
  
  create_gnps_table <- function(table, columns) {
    value_columns <- setdiff(columns, "compound_id")
    definitions <- c(
      '"compound_id" TEXT NOT NULL PRIMARY KEY',
      paste(quote_id(value_columns), "TEXT"),
      paste(
        'FOREIGN KEY ("compound_id")',
        'REFERENCES "ms_compound" ("compound_id")',
        "ON DELETE CASCADE ON UPDATE CASCADE"
      )
    )
    
    DBI::dbExecute(con, paste0(
      "CREATE TABLE ", quote_id(table),
      " (", paste(definitions, collapse = ", "), ")"
    ))
  }
  
  DBI::dbWithTransaction(con, {
    table_exists <- DBI::dbExistsTable(con, "gnps")
    migrate <- FALSE
    
    if (table_exists) {
      info <- DBI::dbGetQuery(con, "PRAGMA table_info(gnps)")
      fk <- DBI::dbGetQuery(con, "PRAGMA foreign_key_list(gnps)")
      
      has_pk <- identical(info$name[info$pk > 0L], "compound_id")
      has_fk <- any(
        fk[["from"]] == "compound_id" &
          fk[["table"]] == "ms_compound" &
          fk[["to"]] == "compound_id" &
          fk[["on_delete"]] == "CASCADE" &
          fk[["on_update"]] == "CASCADE",
        na.rm = TRUE
      )
      migrate <- !has_pk || !has_fk
      
      gnps <- DBI::dbGetQuery(con, "
        SELECT CAST(m.compound_id AS TEXT) AS parent_compound_id, g.*
        FROM gnps AS g
        INNER JOIN ms_compound AS m
          ON m.compound_id = g.compound_id
      ")
      gnps$compound_id <- gnps$parent_compound_id
      gnps$parent_compound_id <- NULL
    } else {
      gnps <- data.frame(compound_id = character())
    }
    
    for (slot in setdiff(gnps_slots, names(gnps))) {
      gnps[[slot]] <- rep(NA_character_, nrow(gnps))
    }
    
    missing_ids <- setdiff(inp.x$compound_id, gnps$compound_id)
    if (length(missing_ids) > 0L) {
      new_rows <- gnps[
        rep(NA_integer_, length(missing_ids)), , drop = FALSE
      ]
      new_rows$compound_id <- missing_ids
      gnps <- rbind(gnps, new_rows)
    }
    
    # Reset only the selected experiment before recomputing its hits.
    experiment_rows <- gnps$compound_id %in% inp.x$compound_id
    gnps[experiment_rows, gnps_slots] <- NA_character_
    
    for (i in seq_len(nrow(inp.x))) {
      sub_id <- inp.x$compound_id[i]
      sub_mz <- inp.x$mass_measured[i]
      sub_rt <- inp.x$retention_time[i] + peakwidth
      
      if (!is.finite(sub_mz) || !is.finite(sub_rt) ||
          is.null(ms2_split[[sub_id]])) {
        next
      }
      
      sub_lowmz <- sub_mz - mzerr
      sub_highmz <- sub_mz + 1.0034 + mzerr
      
      valid_j <- which(
        inp.x$retention_time > sub_rt & is.finite(inp.x$mass_measured)
      )
      gnps_list <- list()
      
      for (j in valid_j) {
        prod_id <- inp.x$compound_id[j]
        prod_mz <- inp.x$mass_measured[j]
        
        isotope_ok <- prod_mz < sub_lowmz || prod_mz > sub_highmz
        adduct_ok <- TRUE
        
        if (!is.null(adduct)) {
          forb_lowmz <- sub_mz + adduct - mzerr
          forb_highmz <- sub_mz + adduct + 1.0034 + mzerr
          adduct_ok <- prod_mz < forb_lowmz || prod_mz > forb_highmz
        }
        
        if (!isotope_ok || !adduct_ok ||
            is.null(ms2_split[[prod_id]])) {
          next
        }
        
        out <- targMS2comp_SQL(
          sub_id, prod_id, ms2_split, IntThres = IntThres
        )
        if (is.null(out) || nrow(out) == 0L) {
          next
        }
        
        mean_count <- (out$COMMON_IONS + out$COMMON_LOSS) / 2
        min_count <- pmin(out$COMMON_IONS, out$COMMON_LOSS)
        mean_score <- (out$DOT_IONS + out$DOT_LOSS) / 2
        
        keep <- which(
          min_count > 0 &
            mean_count > thr1 &
            mean_count / min_count > thr2 &
            mean_score > thr3
        )
        
        if (length(keep) > 0L) {
          gnps_list[[length(gnps_list) + 1L]] <- out[keep, , drop = FALSE]
        }
      }
      
      if (length(gnps_list) > 0L) {
        gnps <- rank.GNPS_SQL(do.call(rbind, gnps_list), gnps, inp.x)
      }
    }
    
    if (!table_exists) {
      create_gnps_table("gnps", names(gnps))
      DBI::dbAppendTable(con, "gnps", gnps)
    } else if (migrate) {
      DBI::dbExecute(con, "
        CREATE TABLE gnps_unmatched_legacy AS
        SELECT g.*
        FROM gnps AS g
        WHERE NOT EXISTS (
          SELECT 1
          FROM ms_compound AS m
          WHERE m.compound_id = g.compound_id
        )
      ")
      
      create_gnps_table("gnps_migration", names(gnps))
      DBI::dbAppendTable(con, "gnps_migration", gnps)
      DBI::dbExecute(con, 'DROP TABLE "gnps"')
      DBI::dbExecute(
        con, 'ALTER TABLE "gnps_migration" RENAME TO "gnps"'
      )
    } else {
      for (slot in setdiff(gnps_slots, info$name)) {
        DBI::dbExecute(con, paste(
          'ALTER TABLE "gnps" ADD COLUMN', quote_id(slot), "TEXT"
        ))
      }
      
      columns <- c("compound_id", gnps_slots)
      updates <- paste0(
        quote_id(gnps_slots), " = excluded.", quote_id(gnps_slots)
      )
      upsert_sql <- paste0(
        'INSERT INTO "gnps" (',
        paste(quote_id(columns), collapse = ", "),
        ") VALUES (", paste(rep("?", length(columns)), collapse = ", "),
        ') ON CONFLICT ("compound_id") DO UPDATE SET ',
        paste(updates, collapse = ", ")
      )
      
      rows_to_write <- gnps[
        gnps$compound_id %in% inp.x$compound_id, columns, drop = FALSE
      ]
      
      if (nrow(rows_to_write) > 0L) {
        DBI::dbExecute(
          con, upsert_sql, params = unname(as.list(rows_to_write))
        )
      }
    }
    
    gnps
  })
}