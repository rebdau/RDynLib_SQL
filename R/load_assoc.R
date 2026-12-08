#' Load and validate an association table
#'
#' @param Assoc NULL, a data.frame containing previously established
#'        associations, or the path to a tab-delimited association file.
#'
#' @return A list containing:
#' - Assoc_df: the initialized or loaded association table.
#' - assoc_file: the association file path, or NULL.
#'
#' @noRd
#' @author Rebecca Dauwe, Ahlam Mentag
#'
load_assoc <- function(Assoc = NULL) {
  
  assoc_file <- NULL
  
  # Initialize or load association table
  if (is.null(Assoc)) {
    
    Assoc_df <- init_assoc()
    
  } else if (is.character(Assoc) &&
             length(Assoc) == 1L &&
             !is.na(Assoc) &&
             nzchar(Assoc)) {
    
    assoc_file <- Assoc
    
    if (file.exists(assoc_file)) {
      
      Assoc_df <- utils::read.table(
        assoc_file,
        header = TRUE,
        sep = "\t",
        colClasses = "character",
        stringsAsFactors = FALSE
      )
      
    } else {
      
      Assoc_df <- init_assoc()
      
    }
    
  } else if (is.data.frame(Assoc)) {
    
    Assoc_df <- Assoc
    
  } else {
    
    stop("`Assoc` must be NULL, a file path or a data.frame.")
    
  }
  
  # Validate association table structure
  required_cols <- names(init_assoc())
  
  missing_cols <- setdiff(required_cols, names(Assoc_df))
  extra_cols <- setdiff(names(Assoc_df), required_cols)
  
  if (length(missing_cols) > 0L) {
    stop(
      "Invalid association table. Missing columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  if (length(extra_cols) > 0L) {
    stop(
      "Invalid association table. Unexpected columns: ",
      paste(extra_cols, collapse = ", ")
    )
  }
  
  if (anyDuplicated(names(Assoc_df))) {
    stop("Association table contains duplicated column names.")
  }
  
  # Standardize column order and data types
  Assoc_df <- Assoc_df[, required_cols, drop = FALSE]
  Assoc_df[] <- lapply(Assoc_df, as.character)
  
  # Check for missing accession numbers
  accession_cols <- c(
    "ref_compound_accession",
    "ref_experiment_accession",
    "target_compound_accession",
    "target_experiment_accession"
  )
  
  for (col in accession_cols) {
    if (any(is.na(Assoc_df[[col]]) |
            trimws(Assoc_df[[col]]) == "")) {
      stop("Missing accession numbers in column: ", col)
    }
  }
  
  return(list(
    Assoc_df = Assoc_df,
    assoc_file = assoc_file
  ))
}