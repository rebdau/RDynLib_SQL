#' @title Plot local CSPP and GNPS networks
#'
#' @description Follow outgoing edges from the selected compound and plot
#'   the resulting local network for each network type.
#'
#' @param net.lst List of networks. Each network contains a node table
#'   followed by an edge table.
#' @param dbkey Compound ID of the starting node.
#' @param nr_of_seq Maximum number of outgoing edge steps from `dbkey`.
#' @param output_png Optional path for saving both panels to a PNG.
#' @param png_width,png_height PNG dimensions in pixels.
#' @param png_res PNG resolution in pixels per inch.
#'
#' @return A list with the same network names as `net.lst`. Each entry
#'   contains the plotted node table followed by the plotted edge table.
#'   Panels with no graph return two zero-row tables.
#'
#' @author Ahlam Mentag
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
                          png_res = 200) {
  if (!is.null(output_png)) {
    png(output_png, width = png_width, height = png_height, res = png_res)
    on.exit({
      dev.off()
      message("Saved: ", output_png)
    }, add = TRUE)
  }
  
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE, after = FALSE)
  par(mfrow = c(1, 2), mar = c(3, 1, 4, 1))
  
  dbkey <- as.character(dbkey)
  local_net <- net.lst
  
  for (k in seq_along(net.lst)) {
    current_net <- net.lst[[k]]
    nodes.net <- as.data.table(current_net[[1]])
    edges.net <- as.data.table(current_net[[2]])
    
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
      idx <- which(edges.net$compid.sub %in% current)
      if (length(idx) == 0L) break
      
      visited_edges <- c(visited_edges, idx)
      new_nodes <- setdiff(unique(edges.net$compid.prod[idx]), visited_nodes)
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
      directed = TRUE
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
    
    vertex_size <- if ("X2" %in% names(nodes.netloc)) {
      rescale(nodes.netloc$X2, to = c(77, 100))
    } else {
      rep(150, vcount(net))
    }
    
    seed_color <- rgb(1.0, 0.85, 0.20, 0.95)
    product_color <- rgb(1.0, 0.65, 0.75, 0.90)
    v_colors <- ifelse(V(net)$name == dbkey, seed_color, product_color)
    
    ave_dot_power <- as.numeric(edges.netloc$ave.dot) ^ 3
    edge_width <- rescale(ave_dot_power, to = c(1, 14))
    edge_alpha <- rescale(ave_dot_power, to = c(0.15, 0.95))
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
    
    plot_title <- if (k == 1L) "CSPP Network" else "GNPS Network"
    
    plot(
      net,
      layout = lay,
      rescale = FALSE,
      xlim = c(-10, 10),
      ylim = c(-10, 10),
      vertex.color = v_colors,
      vertex.frame.color = "deeppink4",
      vertex.frame.width = 3,
      vertex.size = vertex_size,
      vertex.label = V(net)$name,
      vertex.label.cex = 1.1,
      vertex.label.color = "black",
      vertex.label.font = 2,
      edge.label.dist = 1.5,
      edge.color = edge_colors,
      edge.width = edge_width,
      edge.arrow.size = 1.2,
      edge.arrow.width = 3,
      edge.curved = edge_curve,
      edge.label = edge_labels,
      edge.label.cex = 0.9,
      edge.label.color = "black",
      edge.label.font = 2,
      main = plot_title
    )
    
    legend(
      "bottomright",
      legend = c("Seed / substrate compound", "Product compounds"),
      pt.bg = c(seed_color, product_color),
      col = "deeppink4",
      pch = 21,
      pt.cex = 2,
      bty = "n",
      cex = 1
    )
  }
  
  return(local_net)
}