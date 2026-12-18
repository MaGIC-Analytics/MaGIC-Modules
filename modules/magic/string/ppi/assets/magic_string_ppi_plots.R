# magic_string_ppi_plots.R: the figure of the STRING protein-interaction results. The STRING_PPI
# module sources this file and calls this function for every network it saves; stage notebooks
# source the same file and call the same function on the bundle tables, so a figure is coded once.
#
# Every function takes its data and settings as arguments: it reads no variable of its caller,
# no option and no file, and writes nothing (the random state used for the layout is restored
# afterwards). Sourcing the file only defines the names below and loads no package; packages are
# reached with pkg::.
#
# Functions:
#   ppi_with_seed      evaluate an expression with a fixed seed, leaving the random state as found
#   ppi_draw_network   network of the connected genes of one contrast (ggraph)

PPI_DIRECTION_COLOURS <- c(up = "#B2182B", down = "#2166AC")

# Evaluate `expr` with the random state set by set.seed(seed) under R's default generator kinds,
# then restore the caller's random state (and generator kinds) as found
ppi_with_seed <- function(seed, expr) {
    env <- globalenv()
    had_state <- exists(".Random.seed", envir = env, inherits = FALSE)
    state <- if (had_state) get(".Random.seed", envir = env, inherits = FALSE) else NULL
    kinds <- RNGkind()
    on.exit({
        RNGkind(kinds[1], kinds[2], kinds[3])
        if (had_state) assign(".Random.seed", state, envir = env) else if (exists(".Random.seed", envir = env, inherits = FALSE)) rm(".Random.seed", envir = env)
    }, add = TRUE)
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(seed)
    expr
}

# Network of one contrast (ggraph; returns the plot). `nodes`: one row per gene drawn, columns
# name (the identifier the edges use), label (shown) and direction (up or down); `edges`: columns
# from, to (names) and weight (combined score). The graph keeps the row order of both tables;
# the layout (Fruchterman-Reingold per connected component, components packed side by side) is
# computed with seed 1, so the same tables in the same order give the same figure.
ppi_draw_network <- function(nodes, edges, cid, score_cut, colours = PPI_DIRECTION_COLOURS) {
    nodes[["direction"]] <- factor(as.character(nodes[["direction"]]), levels = c("up", "down"))
    graph <- igraph::graph_from_data_frame(edges[, c("from", "to", "weight")], directed = FALSE,
                                           vertices = nodes[, c("name", "label", "direction")])
    layout <- ppi_with_seed(1L, igraph::layout_components(graph, layout = igraph::layout_with_fr))
    ggraph::ggraph(graph, layout = "manual", x = layout[, 1], y = layout[, 2]) +
        ggraph::geom_edge_link(ggplot2::aes(edge_alpha = weight), colour = "grey45", show.legend = FALSE) +
        ggraph::scale_edge_alpha(range = c(0.35, 1)) +
        ggraph::geom_node_point(ggplot2::aes(colour = direction), size = 3.5) +
        ggraph::geom_node_text(ggplot2::aes(label = label), repel = TRUE, size = 3, seed = 1, max.overlaps = Inf) +
        ggplot2::scale_colour_manual(values = colours, name = "Direction") +
        ggplot2::labs(title = paste0("STRING network: ", cid),
                      subtitle = paste0("top DEGs with at least one edge, combined score >= ", score_cut)) +
        ggraph::theme_graph(base_family = "sans")
}
