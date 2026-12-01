#' @title Plot local CSPP and GNPS networks for a selected compound
#'
#' @description Follow outgoing edges from the selected compound and plot
#'   its local CSPP and GNPS networks. Edge thickness and opacity are based
#'   on the mean fragment and neutral-loss dot-product score. CSPP edges
#'   are labelled with transformation codes, and GNPS edges are labelled
#'   with absolute m/z differences.
#'
#' @param sql_path Path to the SQLite database.
#' @param exp.id Experiment ID.
#' @param dbkey Compound ID of the starting node.
#' @param output_png Optional path for saving both panels to a PNG file.
#' @param min Minimum peak intensity passed to \code{net.nodes_SQL()}.
#' @param nr_of_seq Maximum number of outgoing edge steps from \code{dbkey}.
#' @param thr1,thr2,thr3 Thresholds for retaining edges. For CSPP, they apply
#'   to the matched fragment count, mean fragment coverage, and mean
#'   dot-product score, respectively. For GNPS, they apply to the matched
#'   neutral-loss count, mean fragment coverage, and mean dot-product score,
#'   respectively. CSPP retains values at or above each threshold. GNPS
#'   requires values strictly above each threshold.
#'
#' @return A named list with \code{CSPP} and \code{GNPS} entries. Each entry
#'   contains the local node table followed by the local edge table. The
#'   CSPP edge table contains \code{conv.type}, and the GNPS edge table
#'   contains \code{mz_diff_label}. See \code{\link{net.addit_SQL}} for
#'   definitions of all edge columns. When multiple transformations connect
#'   the same substrate and product, the CSPP edge table keeps one row per
#'   transformation and the plot combines their labels on one edge.
#'
#' @author Ahlam Mentag, Rebecca Dauwe
#' @export
Overall.net_SQL <- function(sql_path,
                            exp.id,
                            dbkey,
                            output_png = NULL,
                            min,
                            nr_of_seq = 2,
                            thr1 = 0,
                            thr2 = 0,
                            thr3 = 0) {
  combined_net <- list(
    CSPP = net.addit_SQL(
      sql_path = sql_path,
      exp.id = exp.id,
      nettype = "CSPP",
      min = min,
      thr1 = thr1,
      thr2 = thr2,
      thr3 = thr3
    ),
    GNPS = net.addit_SQL(
      sql_path = sql_path,
      exp.id = exp.id,
      nettype = "GNPS",
      min = min,
      thr1 = thr1,
      thr2 = thr2,
      thr3 = thr3
    )
  )
  
  # Supply the columns used by the existing Local.net_SQL() plotter.
  plot_net <- lapply(combined_net, function(net) {
    edges <- net[[2L]]
    
    plot_edges <- data.frame(
      compid.sub = edges$compid.sub,
      compid.prod = edges$compid.prod,
      conv.type = if ("mz_diff_label" %in% names(edges)) {
        edges$mz_diff_label
      } else {
        edges$conv.type
      },
      ions.prod = edges$matched_fragments_count,
      ave.common = edges$mean_fragment_coverage,
      ave.dot = edges$score,
      common.nr = edges$coverage_weighted_fragments_count,
      common.nr.rel = edges$normalized_coverage_weighted_fragment_count,
      dot.rel = round(edges$score * 8)
    )
    
    list(net[[1L]], plot_edges)
  })
  
  local_net <- Local.net_SQL(
    net.lst = plot_net,
    dbkey = dbkey,
    nr_of_seq = nr_of_seq,
    output_png = output_png
  )
  
  for (type in names(local_net)) {
    plotted_edges <- local_net[[type]][[2L]]
    full_edges <- combined_net[[type]][[2L]]
    
    plotted_pairs <- paste(plotted_edges$compid.sub, plotted_edges$compid.prod)
    full_pairs <- paste(full_edges$compid.sub, full_edges$compid.prod)
    
    local_net[[type]][[2L]] <- full_edges[
      full_pairs %in% plotted_pairs, , drop = FALSE
    ]
  }
  
  return(local_net)
}