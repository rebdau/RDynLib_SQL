#' @title Register existing curated annotations in maize databases
#'
#' @description
#' Creates the annotation_history table if it does not exist and
#' registers existing curated compound annotations in a DynLib
#' SQLite database.
#'
#' @details
#' One annotation event is generated for each compound whose
#' annotation_status is "curated" and whose name is not missing
#' or empty.
#'
#' Each annotation event records a transition from "missing"
#' to "curated", with the existing compound name stored as new_name.
#'
#' The annotation_history table is created with an automatically
#' incremented primary key and a foreign key referencing
#' ms_compound.compound_id.
#'
#' Existing annotation events are preserved. Duplicate registration
#' of the same compound annotation, author and reference is avoided.
#'
#' The date corresponds to the registration of the annotation
#' in annotation_history, not necessarily to the original
#' annotation date.
#'
#' @param dbfile `character(1)` Path to the SQLite database.
#'
#' @param author `character(1)` Author of the curated annotations.
#' Defaults to "Sandrine Desmet (sasme)".
#'
#' @param reference `character(1)` Reference associated with the
#' curated annotations. Defaults to "Desmet et al., 2021".
#'
#' @param date `character(1)` Registration date in DD/MM/YYYY format.
#' Defaults to the current date.
#'
#' @return Invisibly returns the number of newly registered
#' annotation events. The SQLite database is updated in place.
#'
#' @importFrom DBI dbConnect dbDisconnect dbExecute
#' @importFrom DBI dbExistsTable dbListFields dbWithTransaction
#' @importFrom RSQLite SQLite
#'
#' @author Ahlam Mentag
#'
#' @export
add_maize_annotation_history_SQL <- function(
    dbfile,
    author = "Sandrine Desmet (sasme)",
    reference = "Desmet et al., 2021",
    date = format(Sys.Date(), "%d/%m/%Y")
) {
  
  # Check that the database exists
  if (!file.exists(dbfile)) {
    stop("Database does not exist: ", dbfile)
  }
  
  # Connect to the database
  con <- DBI::dbConnect(RSQLite::SQLite(), dbfile)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  # Enable foreign key constraints
  DBI::dbExecute(con, "PRAGMA foreign_keys = ON")
  
  # Check that ms_compound exists
  if (!DBI::dbExistsTable(con, "ms_compound")) {
    stop("The ms_compound table does not exist.")
  }
  
  # Check required columns
  required_cols <- c(
    "compound_id",
    "compound_accession",
    "name",
    "annotation_status",
    "expid"
  )
  
  missing_cols <- setdiff(
    required_cols,
    DBI::dbListFields(con, "ms_compound")
  )
  
  if (length(missing_cols) > 0L) {
    stop(
      "Missing columns in ms_compound: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  # Create the table and register annotations in a transaction
  n_added <- DBI::dbWithTransaction(con, {
    
    # Create annotation_history if it does not exist
    DBI::dbExecute(con, "
            CREATE TABLE IF NOT EXISTS annotation_history (
                annotation_id INTEGER PRIMARY KEY AUTOINCREMENT,
                compound_id TEXT NOT NULL,
                compound_accession TEXT,
                date TEXT NOT NULL,
                author TEXT,
                annotation_type TEXT,
                previous_name TEXT,
                new_name TEXT,
                previous_status TEXT,
                new_status TEXT,
                source_database TEXT,
                source_experiment_accession TEXT,
                source_compound_accession TEXT,
                description TEXT,
                \"references\" TEXT,
                expid INTEGER,

                FOREIGN KEY (compound_id)
                    REFERENCES ms_compound(compound_id)
                    ON UPDATE NO ACTION
                    ON DELETE NO ACTION
            )
        ")
    
    # Insert existing curated annotations
    DBI::dbExecute(con, "
            INSERT INTO annotation_history (
                compound_id,
                compound_accession,
                date,
                author,
                annotation_type,
                previous_name,
                new_name,
                previous_status,
                new_status,
                source_database,
                source_experiment_accession,
                source_compound_accession,
                description,
                \"references\",
                expid
            )
            SELECT
                mc.compound_id,
                mc.compound_accession,
                ?,
                ?,
                'manual annotation',
                NULL,
                mc.name,
                'missing',
                'curated',
                NULL,
                NULL,
                NULL,
                'Registration of an existing curated annotation.',
                ?,
                mc.expid

            FROM ms_compound AS mc

            WHERE mc.annotation_status = 'curated'
              AND mc.name IS NOT NULL
              AND TRIM(mc.name) != ''

              AND NOT EXISTS (
                  SELECT 1
                  FROM annotation_history AS ah
                  WHERE ah.compound_id = mc.compound_id
                    AND ah.new_name = mc.name
                    AND ah.new_status = 'curated'
                    AND ah.author = ?
                    AND ah.\"references\" = ?
              )
        ",
                   params = list(
                     date,
                     author,
                     reference,
                     author,
                     reference
                   ))
  })
  
  message(
    basename(dbfile),
    ": ",
    n_added,
    " curated annotation event(s) added."
  )
  
  invisible(n_added)
}