#' @title generating the nodes and edges for the experiment-based global network.
#'
#' @description 
#' The retrieve_network_SQL() function is responsible for generating lists of network  
#' nodes and edges by the net.nodes_SQL() and either the allCSPP_SQL() 
#' or allGNPS_SQL() functions, respectively. This generates the nodes and edges 
#' for the experiment-based global network. Only edges are retained that pass 
#' certain CID spectral similarity thresholds.
#' 
#' @param sql_path 'character(1)' path to the sqlite database.
#' 
#' @param exp.id 'number(1)' experiment to use for network generation.
#' 
#' @param nettype Character string specifying the network type:
#'   "CSPP" or "GNPS".
#' 
#' @param nr_col number of columns in the compound_add and gnps_add tables.
#' 
#' @param min 'numeric(1)' minimum intensity for the spectra.
#' 
#' @param thr1 Numeric. Minimum number of matched fragment ions.
#'
#' @param thr2 Numeric between 0 and 1. Minimum mean fragment
#'   coverage across the two compared spectra.
#'
#' @param thr3 Numeric between 0 and 1. Minimum mean of the
#'   fragment ion and neutral loss dot product similarity scores.
#' 
#' @param node_attribute Character string specifying a column in
#'   the ms_compound table, or a vector of compound-associated
#'   values used for node coloring. Defaults to "annotation_status".
#'   Custom vectors should preferably be named using compound IDs.
#'   Unnamed vectors must contain one value per compound in the
#'   selected experiment, ordered by compound_id.
#'   Set to NULL to disable retrieval of node attributes.
#'   If the default annotation_status column is absent, no
#'   additional node attribute is retrieved.
#'   
#' @return A list containing the node table followed by the edge table. When
#'   available, the node table includes a node_attribute column containing
#'   compound-associated values that can be used for node coloring during
#'   network visualization.
#'
#' @section Returned edge columns:
#' \describe{
#'   \item{\code{compid.sub}}{Compound ID of the substrate feature.}
#'   \item{\code{compid.prod}}{Compound ID of the product feature.}
#'   \item{\code{conv.type} (CSPP only)}{Biochemical transformation code,
#'     such as \code{OXY} or \code{HEX}.}
#'   \item{\code{mz_diff_label} (GNPS only)}{Text representation of
#'     \code{mz_diff} used to label the edge in the plot.}
#'   \item{\code{matched_fragments_count}}{Number of fragment peaks matched
#'     by \code{CommonDotProd()} using fragment m/z values (\code{COMMON_IONS}).}
#'   \item{\code{mean_fragment_coverage}}{Mean of the substrate and product
#'     fragment coverages, rounded to three decimal places. Each spectrum
#'     contributes equally.}
#'   \item{\code{score}}{Mean of \code{fragment_score} and
#'     \code{neutral_loss_score}, rounded to three decimal places.}
#'   \item{\code{fragment_score}}{Dot-product score returned by
#'     \code{CommonDotProd()} for fragment m/z values (\code{DOT_IONS}).}
#'   \item{\code{neutral_loss_score}}{Dot-product score returned by
#'     \code{CommonDotProd()} for neutral-loss values (\code{DOT_LOSS}).
#'     Each neutral-loss value is calculated as precursor m/z minus
#'     fragment m/z.}
#'   \item{\code{coverage_weighted_fragments_count}}{Product of
#'     \code{matched_fragments_count} and \code{mean_fragment_coverage}.
#'     This value can be fractional.}
#'   \item{\code{normalized_coverage_weighted_fragment_count}}{
#'     Coverage-weighted fragment count divided by its maximum across
#'     retained edges of the same network type, before selecting the local
#'     network. The highest value is 1 when the maximum is positive.
#'     A zero maximum leaves the values at zero. The normalization depends
#'     on which edges pass the filters.}
#'   \item{\code{mz_diff}}{Absolute difference between the measured m/z values
#'     of the substrate and product, rounded to two decimal places. CSPP uses
#'     charge-corrected values when a charge file was supplied.}
#'   \item{\code{substrate_fragment_coverage}}{Matched fragment count
#'     divided by the number of retained substrate peaks (\code{FORW_IONS}).}
#'   \item{\code{product_fragment_coverage}}{Matched fragment count
#'     divided by the number of retained product peaks (\code{REV_IONS}).}
#'   \item{\code{substrate_neutral_loss_coverage}}{Matched neutral-loss count
#'     (\code{COMMON_LOSS}) divided by the number of retained substrate peaks
#'     (\code{FORW_LOSS}).}
#'   \item{\code{product_neutral_loss_coverage}}{Matched neutral-loss count
#'     (\code{COMMON_LOSS}) divided by the number of retained product peaks
#'     (\code{REV_LOSS}).}
#' }
#' Component metrics missing from older CSPP entries are returned as \code{NA}.
#' 
#' @import DBI
#' @import RSQLite
#' @author Rebecca Dauwe, Ahlam Mentag
#' 
#' @export
retrieve_network_SQL <- function(sql_path,
                          exp.id,
                          nettype,
                          nr_col = NULL,
                          min = 0,
                          thr1 = 3,
                          thr2 = 0.1,
                          thr3 = 0.2,
                          node_attribute = "annotation_status") {
  if (!is.character(nettype) || length(nettype) != 1L ||
      !nettype %in% c("CSPP", "GNPS")) {
    stop("Type of net should be CSPP or GNPS.")
  }
  
  con <- DBI::dbConnect(RSQLite::SQLite(), sql_path)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  compound_fields <- DBI::dbListFields(con, "ms_compound")
  
  selected_fields <- c("compound_id", "mass_measured")
  
  if (is.character(node_attribute) &&
      length(node_attribute) == 1L &&
      is.null(names(node_attribute))) {
    
    if (node_attribute %in% compound_fields) {
      selected_fields <- unique(c(selected_fields, node_attribute))
    } else if (node_attribute != "annotation_status") {
      stop("Column not found in ms_compound: ", node_attribute)
    }
  }
  
  compounds <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT ",
      paste(DBI::dbQuoteIdentifier(con, selected_fields),
            collapse = ", "),
      " FROM ms_compound WHERE expid = ? ORDER BY compound_id"
    ),
    params = list(exp.id)
  )
  
  if (nrow(compounds) == 0L) {
    stop("No compounds found for expid = ", exp.id)
  }
  
  nodes.net <- net.nodes_SQL(
    sql_path = sql_path,
    exp.id = exp.id,
    min = min
  )
  
  if (!is.null(node_attribute)) {
    
    if (is.character(node_attribute) &&
        length(node_attribute) == 1L &&
        is.null(names(node_attribute))) {
      
      # Attribute retrieved from ms_compound
      if (node_attribute %in% names(compounds)) {
        attribute_values <- compounds[[node_attribute]]
        names(attribute_values) <- as.character(compounds$compound_id)
      } else {
        attribute_values <- NULL
      }
      
    } else {
      
      # Custom vector supplied by the user
      attribute_values <- node_attribute
      
      if (is.null(names(attribute_values))) {
        
        if (length(attribute_values) != nrow(compounds)) {
          stop(
            "An unnamed node_attribute vector must contain ",
            "one value per compound in the selected experiment."
          )
        }
        
        names(attribute_values) <- as.character(compounds$compound_id)
        
      } else if (anyDuplicated(names(attribute_values))) {
        
        stop("Duplicated compound IDs in node_attribute.")
      }
    }
    
    if (!is.null(attribute_values)) {
      
      nodes.net$node_attribute <- unname(
        attribute_values[as.character(nodes.net$compound_id)]
      )
      
      attr(nodes.net, "node_attribute_label") <-
        if (is.character(node_attribute) &&
            length(node_attribute) == 1L &&
            is.null(names(node_attribute))) {
          node_attribute
        } else {
          "Custom attribute"
        }
    }
  }
  
  if (is.null(nr_col)) {
    table_name <- if (nettype == "CSPP") "compound_add" else "gnps_add"
    table_info <- DBI::dbGetQuery(
      con,
      paste0("PRAGMA table_info(", table_name, ")")
    )
    nr_col <- nrow(table_info)
  }
  
  read_edges <- if (nettype == "CSPP") allCSPP_SQL else allGNPS_SQL
  edges.net <- as.data.frame(read_edges(
    sql_path = sql_path,
    exp.id = exp.id,
    nr_col = nr_col,
    thr1 = thr1,
    thr2 = thr2,
    thr3 = thr3
  ))
  
  n <- nrow(edges.net)
  
  numeric_column <- function(name) {
    if (name %in% names(edges.net)) {
      return(as.numeric(edges.net[[name]]))
    }
    rep(NA_real_, n)
  }
  
  character_column <- function(name, default = NA_character_) {
    if (name %in% names(edges.net)) {
      return(as.character(edges.net[[name]]))
    }
    rep(default, n)
  }
  
  substrate_id <- character_column("compid.sub")
  product_id <- character_column("compid.prod")
  matched <- numeric_column("matched_fragments_count")
  substrate_coverage <- numeric_column("substrate_fragment_coverage")
  product_coverage <- numeric_column("product_fragment_coverage")
  
  score <- numeric_column("score")
  coverage <- numeric_column("mean_fragment_coverage")
  
  if (nettype == "GNPS") {
    mz_by_id <- setNames(
      compounds$mass_measured,
      as.character(compounds$compound_id)
    )
    mz_diff <- round(abs(
      unname(mz_by_id[product_id]) - unname(mz_by_id[substrate_id])
    ), 2)
    edge_label <- as.character(mz_diff)
  } else {
    mz_diff <- numeric_column("mz_diff")
    edge_label <- character_column("conv.type", "CSPP")
  }
  
  weighted_count <- matched * coverage
  max_weighted_count <- max(c(0, weighted_count), na.rm = TRUE)
  if (max_weighted_count == 0) {
    max_weighted_count <- 1
  }
  
  edges.net <- data.frame(
    compid.sub = substrate_id,
    compid.prod = product_id,
    conv.type = edge_label,
    matched_fragments_count = matched,
    mean_fragment_coverage = coverage,
    score = score,
    fragment_score = numeric_column("fragment_score"),
    neutral_loss_score = numeric_column("neutral_loss_score"),
    coverage_weighted_fragments_count = weighted_count,
    normalized_coverage_weighted_fragment_count =
      weighted_count / max_weighted_count,
    mz_diff = mz_diff,
    substrate_fragment_coverage = substrate_coverage,
    product_fragment_coverage = product_coverage,
    substrate_neutral_loss_coverage =
      numeric_column("substrate_neutral_loss_coverage"),
    product_neutral_loss_coverage =
      numeric_column("product_neutral_loss_coverage")
  )
  
  if (nettype == "GNPS") {
    names(edges.net)[names(edges.net) == "conv.type"] <- "mz_diff_label"
  }
  
  if (n == 0L) {
    message(nettype, " network is empty.")
  }
  
  list(nodes.net, edges.net)
}