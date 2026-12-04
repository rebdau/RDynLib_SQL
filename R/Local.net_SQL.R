#' @title Plot local CSPP and GNPS networks
#'
#' @description Follow outgoing edges from the selected compound and plot the
#'   resulting local network for each network type. When attribute-based node
#'   coloring is used, the starting compound is distinguished from the other
#'   compounds by a thicker black node border.
#'
#' @param net.lst A network or a list of networks returned by
#'   \code{net.addit_SQL()}. The network type (CSPP or GNPS)
#'   is automatically detected.
#' @param dbkey Compound ID of the starting node.
#' @param nr_of_seq Maximum number of successive edge steps
#'   from the selected compound.
#' @param direction Character string specifying the direction of CSPP network
#'   exploration: "outgoing", "incoming", or "both". Defaults to "outgoing".
#'   GNPS-like networks are undirected and not affected by this argument.
#' @param show_edge_labels Logical. Whether to display edge labels,
#'   corresponding to biochemical conversion codes for CSPP networks
#'   and the associated edge labels for GNPS-like networks.
#'   Defaults to TRUE.
#' @param output_png Optional path for saving both panels to a PNG.
#' @param png_width,png_height PNG dimensions in pixels.
#' @param png_res PNG resolution in pixels per inch.
#' @param color_nodes Logical. Color nodes according to the
#'   node_attribute column of the network node table, if available.
#'   Defaults to TRUE.
#' @param node_colors Optional named character vector specifying
#'   colors for attribute categories. Names must correspond to
#'   attribute values. Colors are assigned automatically by default.
#' @param show_legend Logical. Display the node color legend when
#'   attribute-based coloring is used. Defaults to TRUE.
#' @param layout Optional vector specifying the number of rows and
#'   columns of the plotting layout. If NULL (default), networks are
#'   arranged in a single row. If FALSE, the existing graphical
#'   layout is preserved.
#' @return Invisibly returns an igraph object containing the
#'   visualized network.
#'
#' @return A list with the same network names as `net.lst`. Each entry
#'   contains the plotted node table followed by the plotted edge table.
#'   Panels with no graph return two zero-row tables.
#'
#' @author Rebecca Dauwe, Ahlam Mentag
#' @import igraph
#' @import scales
#' @importFrom data.table as.data.table
#' @export
Local.net_SQL <- function(net.lst,
                          dbkey,
                          nr_of_seq = 2,
                          output_png = NULL,
                          png_width = 6000,
                          png_height = 3000,
                          png_res = 200,
                          vertex_size = 10,
                          label_size = 0.5,
                          edge_label_size = 0.4,
                          direction = c("outgoing", "incoming", "both"),
                          show_edge_labels = TRUE,
                          color_nodes = TRUE,
                          node_colors = NULL,
                          show_legend = TRUE,
                          layout = NULL) {
  
  direction <- match.arg(direction)
  
  # Convert a single network into a list of networks
  if (is.list(net.lst) &&
      length(net.lst) == 2L &&
      all(vapply(net.lst, is.data.frame, logical(1)))) {
    net.lst <- list(net.lst)
  }
  
  if (!is.null(output_png)) {
    png(output_png, width = png_width, height = png_height, res = png_res)
    on.exit({
      dev.off()
      message("Saved: ", output_png)
    }, add = TRUE)
  }
  
  # Adapt the number of plotting panels to the number of networks
  # Define graphical layout
  if (!identical(layout, FALSE)) {
    
    if (is.null(layout)) {
      layout <- c(1, length(net.lst))
    }
    
    if (!is.numeric(layout) ||
        length(layout) != 2L ||
        any(!is.finite(layout)) ||
        any(layout < 1) ||
        any(layout != floor(layout))) {
      stop("layout must be NULL, FALSE or c(nrow, ncol).")
    }
    
    old_par <- par(c("mfrow", "mar"))
    on.exit(par(old_par), add = TRUE, after = FALSE)
    
    par(mfrow = layout, mar = c(1, 1, 2, 1))
  }
  
  dbkey <- as.character(dbkey)
  local_net <- net.lst
  
  for (k in seq_along(net.lst)) {
    current_net <- net.lst[[k]]
    nodes.net <- as.data.table(current_net[[1]])
    edges.net <- as.data.table(current_net[[2]])
    
    # Determine network type
    if ("mz_diff_label" %in% names(edges.net)) {
      net_type <- "GNPS"
    } else if (!is.null(names(net.lst)) &&
               names(net.lst)[k] %in% c("CSPP", "GNPS")) {
      net_type <- names(net.lst)[k]
    } else if ("conv.type" %in% names(edges.net)) {
      net_type <- "CSPP"
    } else {
      stop("Unable to determine network type.")
    }
    
    # GNPS-like networks are undirected
    exploration_direction <- if (net_type == "GNPS") {
      "both"
    } else {
      direction
    }
    names(local_net)[k] <- net_type
    plot_title <- paste(net_type, "Network -", dbkey)
    
    # Support edge tables returned directly by net.addit_SQL()
    if ("normalized_coverage_weighted_fragment_count" %in% names(edges.net)) {
      edges.net[, common.nr.rel := normalized_coverage_weighted_fragment_count]
    }
    
    if ("score" %in% names(edges.net)) {
      edges.net[, ave.dot := score]
      edges.net[, dot.rel := round(score * 8)]
    }
    
    if ("mz_diff_label" %in% names(edges.net)) {
      edges.net[, conv.type := mz_diff_label]
    }
    
    # Standardize compound identifiers
    nodes.net[, compound_id := as.character(compound_id)]
    edges.net[, compid.sub := as.character(compid.sub)]
    edges.net[, compid.prod := as.character(compid.prod)]
    
    plotted_edge_cols <- intersect(
      c("compid.sub", "compid.prod", "common.nr.rel",
        "dot.rel", "ave.dot", "conv.type"),
      names(edges.net)
    )
    local_net[[k]] <- list(
      nodes.net[0L],
      edges.net[0L, ..plotted_edge_cols]
    )
    
    if (nrow(edges.net) == 0L) {
      plot.new()
      title(main = paste("Network", k, "- empty"))
      next
    }
    
    valid.nodes <- nodes.net$compound_id
    edges.net <- edges.net[
      !is.na(compid.sub) & !is.na(compid.prod) &
        compid.sub %in% valid.nodes & compid.prod %in% valid.nodes
    ]
    
    if (!(dbkey %in% valid.nodes)) {
      plot.new()
      title(main = paste("compound_id not found:", dbkey))
      next
    }
    
    current <- dbkey
    visited_edges <- integer()
    visited_nodes <- dbkey
    
    for (i in seq_len(nr_of_seq)) {
      
      idx <- switch(
        exploration_direction,
        outgoing = which(edges.net$compid.sub %in% current),
        incoming = which(edges.net$compid.prod %in% current),
        both = which(
          edges.net$compid.sub %in% current |
            edges.net$compid.prod %in% current
        )
      )
      
      if (length(idx) == 0L) break
      
      visited_edges <- c(visited_edges, idx)
      
      new_nodes <- switch(
        exploration_direction,
        outgoing = edges.net$compid.prod[idx],
        incoming = edges.net$compid.sub[idx],
        both = c(
          edges.net$compid.sub[idx],
          edges.net$compid.prod[idx]
        )
      )
      
      new_nodes <- setdiff(unique(new_nodes), visited_nodes)
      
      if (length(new_nodes) == 0L) break
      
      visited_nodes <- c(visited_nodes, new_nodes)
      current <- new_nodes
    }
    
    all_idx <- unique(visited_edges)
    
    if (length(all_idx) == 0L) {
      plot.new()
      title(main = "No conversions")
      next
    }
    
    edges.netloc <- edges.net[all_idx]
    
    if ("conv.type" %in% names(edges.netloc)) {
      edges.netloc <- edges.netloc[
        ,
        .(
          common.nr.rel = max(as.numeric(common.nr.rel), na.rm = TRUE),
          dot.rel = max(as.numeric(dot.rel), na.rm = TRUE),
          ave.dot = max(as.numeric(ave.dot), na.rm = TRUE),
          conv.type = paste(unique(conv.type), collapse = "/")
        ),
        by = .(compid.sub, compid.prod)
      ]
    } else {
      edges.netloc <- edges.netloc[
        ,
        .(
          common.nr.rel = max(as.numeric(common.nr.rel), na.rm = TRUE),
          dot.rel = max(as.numeric(dot.rel), na.rm = TRUE),
          ave.dot = max(as.numeric(ave.dot), na.rm = TRUE)
        ),
        by = .(compid.sub, compid.prod)
      ]
    }
    
    edges.netloc[!is.finite(common.nr.rel), common.nr.rel := 0.01]
    edges.netloc[!is.finite(dot.rel), dot.rel := 1]
    edges.netloc[!is.finite(ave.dot), ave.dot := 0]
    
    edge_labels <- if ("conv.type" %in% names(edges.netloc)) {
      edges.netloc$conv.type
    } else {
      round(edges.netloc$ave.dot, 3)
    }
    
    nodes.ids <- unique(c(edges.netloc$compid.sub, edges.netloc$compid.prod))
    nodes.netloc <- nodes.net[compound_id %in% nodes.ids]
    
    local_net[[k]] <- list(nodes.netloc, edges.netloc)
    
    net <- graph_from_data_frame(
      d = as.data.frame(edges.netloc),
      vertices = as.data.frame(nodes.netloc),
      directed = (net_type == "CSPP")
    )
    
    set.seed(42)
    lay <- layout_with_graphopt(
      net,
      niter = 20000,
      charge = 0.2,
      mass = 50,
      spring.length = 300,
      spring.constant = 0.002
    )
    lay <- norm_coords(lay, xmin = -8, xmax = 8, ymin = -8, ymax = 8)
    
    seed_color <- rgb(1.0, 0.85, 0.20, 0.95)
    product_color <- rgb(1.0, 0.65, 0.75, 0.90)
    v_colors <- ifelse(V(net)$name == dbkey, seed_color, product_color)
    
    is_seed <- igraph::V(net)$name == dbkey
    
    v_frame_colors <- ifelse(
      is_seed, "black", "grey40"
    )
    
    v_frame_widths <- ifelse(
      is_seed, 3, 1
    )
    
    color_info <- list(palette = NULL)
    
    if (color_nodes) {
      
      color_info <- network_node_colors(
        net,
        node_colors = node_colors,
        reference_values = nodes.net$node_attribute
      )
      
      if (length(color_info$palette) > 0L) {
        v_colors <- color_info$colors
      }
    }
    
    ave_dot_power <- as.numeric(edges.netloc$ave.dot) ^ 3
    edge_width <- scales::rescale(ave_dot_power, to = c(1, 5))
    edge_alpha <- scales::rescale(ave_dot_power, to = c(0.15, 0.95))
    edge_colors <- vapply(
      edge_alpha,
      function(a) adjustcolor("steelblue", alpha.f = a),
      character(1)
    )
    
    edge_curve <- ave(
      seq_len(nrow(edges.netloc)),
      edges.netloc$compid.sub,
      FUN = function(idx) {
        if (length(idx) == 1L) {
          0.15
        } else {
          seq(-0.45, 0.45, length.out = length(idx))
        }
      }
    )
    

    plot(
      net,
      layout = lay,
      rescale = FALSE,
      xlim = c(-10, 10),
      ylim = c(-10, 10),
      vertex.color = v_colors,
      vertex.frame.color = v_frame_colors,
      vertex.frame.width = v_frame_widths,
      vertex.size = vertex_size * 10,
      vertex.label = V(net)$name,
      vertex.label.cex = label_size,
      vertex.label.color = "black",
      vertex.label.font = 1,
      edge.label.dist = 1.5,
      edge.color = edge_colors,
      edge.width = edge_width,
      edge.arrow.size = 0.5,
      edge.arrow.width = 1.5,
      edge.curved = edge_curve,
      edge.label = if (show_edge_labels) edge_labels else NA,
      edge.label.cex = edge_label_size,
      edge.label.color = "black",
      edge.label.font = 1,
      main = plot_title
    )
    
    if (show_legend) {
      
      if (length(color_info$palette) > 0L) {
        
        graphics::legend(
          "bottomleft",
          legend = names(color_info$palette),
          pt.bg = unname(color_info$palette),
          col = "grey40",
          pch = 21,
          pt.cex = 1.5,
          bty = "n",
          cex = 0.8
        )
        
        graphics::legend(
          "bottomright",
          legend = "Starting compound",
          pch = 21,
          pt.bg = NA,
          col = "black",
          pt.lwd = 3,
          pt.cex = 1.5,
          bty = "n",
          cex = 0.8
        )
        
      } else {
        
        graphics::legend(
          "bottomright",
          legend = c("Starting compound", "Connected compounds"),
          pt.bg = c(seed_color, product_color),
          col = c("black", "grey40"),
          pch = 21,
          pt.cex = 1.5,
          bty = "n",
          cex = 0.8
        )
      }
    }
  }
  
  return(local_net)
}