#' Assign colors to network nodes
#'
#' @param g An igraph network object.
#' @param node_colors Optional named vector of category colors.
#' @param reference_values Attribute values from the complete network.
#' @param default_color Color used for missing attribute values.
#'
#' @return A list containing vertex colors and a named color palette.
#'
#' @author Rebecca Dauwe
#' @keywords internal
#' @noRd
network_node_colors <- function(
    g,
    node_colors = NULL,
    reference_values = NULL,
    default_color = "grey80") {
  
  result <- list(
    colors = rep(default_color, igraph::vcount(g)),
    palette = NULL
  )
  
  if (!"node_attribute" %in% igraph::vertex_attr_names(g)) {
    return(result)
  }
  
  values <- as.character(
    igraph::vertex_attr(g, "node_attribute")
  )
  
  if (is.null(reference_values)) {
    reference_values <- values
  }
  
  reference_values <- as.character(reference_values)
  
  categories <- sort(unique(
    reference_values[
      !is.na(reference_values) & nzchar(reference_values)
    ]
  ))
  
  if (length(categories) == 0L) {
    return(result)
  }
  
  # Automatically generate category colors
  palette <- setNames(
    grDevices::hcl.colors(length(categories), palette = "Dark 3"),
    categories
  )
  
  # Override automatic colors with user-defined colors
  if (!is.null(node_colors)) {
    
    if (is.null(names(node_colors)) ||
        anyDuplicated(names(node_colors)) ||
        anyNA(names(node_colors)) ||
        any(!nzchar(names(node_colors)))) {
      stop("node_colors must be a uniquely named color vector.")
    }
    
    common_categories <- intersect(
      names(node_colors), categories
    )
    
    palette[common_categories] <- node_colors[common_categories]
  }
  
  colors <- unname(palette[values])
  colors[is.na(colors)] <- default_color
  
  if (any(is.na(values) | !nzchar(values))) {
    palette <- c(palette, "Missing value" = default_color)
  }
  
  list(
    colors = colors,
    palette = palette
  )
}