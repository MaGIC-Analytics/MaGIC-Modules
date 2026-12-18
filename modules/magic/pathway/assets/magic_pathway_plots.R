# magic_pathway_plots.R: the figures of the pathway enrichment results. The PATHWAY module sources
# this file and calls these functions for every figure it saves; stage notebooks source the same
# file and call the same functions on the bundle tables, so a figure is coded once.
#
# Every function takes its data and settings as arguments: it reads no variable of its caller,
# no option and no file, and writes nothing. Sourcing the file only defines the names below and
# loads no package; packages are reached with pkg:: (plotly only by the interactive function).
#
# The tables the functions take are those of the bundle: a GSEA or ORA results table, a GSEA
# ranking table (gene_id, gene_name, statistic; the genes in the order fgsea saw them) and a
# GSEA members table (gs_name, gene_ids: the comma-separated gene_id values of the set's genes
# that are in the ranking).
#
# Functions:
#   pw_short_label         set names cut to 60 characters, made unique
#   pw_neg_log10           -log10 of a p-value, at most 300
#   pw_plot_theme          the ggplot2 theme of the figures
#   pw_gsea_dotplot_rows   the GSEA rows a dot plot shows, in its order
#   pw_gsea_dotplot        GSEA dot plot (ggplot2)
#   pw_ora_dotplot_rows    the ORA rows a dot plot shows, in its order
#   pw_ora_dotplot         ORA dot plot (ggplot2)
#   pw_dot_height          height in inches of a dot plot
#   pw_running_score       running enrichment score of one set at its hits (fgsea's statistic)
#   pw_member_ranks        ranks of the members of every set of a members table in a ranking
#   pw_gsea_curves         static running-enrichment curves of several sets (fgsea::plotEnrichment, cowplot)
#   pw_gsea_curves_plotly  interactive running-enrichment curve with a set dropdown (plotly)

# ---- labels and theme -------------------------------------------------------------------------

pw_short_label <- function(x) make.unique(ifelse(nchar(x) > 60, paste0(substr(x, 1L, 57L), "..."), x), sep = " #")

pw_neg_log10 <- function(p) -log10(pmax(p, 1e-300))

pw_plot_theme <- function() {
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(plot.title = ggplot2::element_text(size = 11), panel.grid.minor = ggplot2::element_blank())
}

# ---- dot plots --------------------------------------------------------------------------------

# The rows of a GSEA results table a dot plot shows: by padj, then pvalue, then gs_name, at most n
pw_gsea_dotplot_rows <- function(d, n) {
    utils::head(d[order(d[["padj"]], d[["pvalue"]], d[["gs_name"]], method = "radix", na.last = TRUE), , drop = FALSE], n)
}

# GSEA dot plot of the significant rows `d` of one contrast and database (ggplot2; returns the plot)
pw_gsea_dotplot <- function(d, cid, db, alpha, top_n) {
    d <- pw_gsea_dotplot_rows(d, top_n)
    d[["label"]] <- pw_short_label(d[["gs_name"]])
    d[["label"]] <- factor(d[["label"]], levels = rev(d[["label"]]))
    d[["neg_log10_padj"]] <- pw_neg_log10(d[["padj"]])
    ggplot2::ggplot(d, ggplot2::aes(x = .data[["nes"]], y = .data[["label"]], size = .data[["size"]], colour = .data[["neg_log10_padj"]])) +
        ggplot2::geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed") +
        ggplot2::geom_point() +
        ggplot2::scale_colour_viridis_c(name = "-log10 padj") +
        ggplot2::scale_size_area(name = "set size", max_size = 7) +
        ggplot2::labs(x = "normalised enrichment score (NES)", y = NULL, title = paste0("GSEA: ", cid, " (", db, ")"),
                      subtitle = paste0("sets with padj < ", alpha, ", at most ", top_n, ", by padj")) +
        pw_plot_theme()
}

# The rows of an ORA results table a dot plot shows: by padj, pvalue, direction, gs_name, at most n
pw_ora_dotplot_rows <- function(d, n) {
    utils::head(d[order(d[["padj"]], d[["pvalue"]], d[["direction"]], d[["gs_name"]], method = "radix", na.last = TRUE), , drop = FALSE], n)
}

# ORA dot plot of the significant rows `d` of one contrast and database, one panel per DEG
# direction (ggplot2; returns the plot)
pw_ora_dotplot <- function(d, cid, db, alpha, top_n) {
    d <- pw_ora_dotplot_rows(d, top_n)
    d[["direction"]] <- factor(d[["direction"]], levels = c("up", "down", "all"))
    labels <- unique(pw_short_label(unique(d[["gs_name"]])))
    names(labels) <- unique(d[["gs_name"]])
    d[["label"]] <- factor(labels[d[["gs_name"]]], levels = rev(labels))
    d[["neg_log10_padj"]] <- pw_neg_log10(d[["padj"]])
    ggplot2::ggplot(d, ggplot2::aes(x = .data[["fold_enrichment"]], y = .data[["label"]], size = .data[["n_overlap"]], colour = .data[["neg_log10_padj"]])) +
        ggplot2::geom_point() +
        ggplot2::facet_grid(rows = ggplot2::vars(.data[["direction"]]), scales = "free_y", space = "free_y") +
        ggplot2::scale_colour_viridis_c(name = "-log10 padj") +
        ggplot2::scale_size_area(name = "DEGs in set", max_size = 7) +
        ggplot2::labs(x = "fold enrichment", y = NULL, title = paste0("ORA: ", cid, " (", db, ")"),
                      subtitle = paste0("sets with padj < ", alpha, ", at most ", top_n, ", by padj; panels by DEG direction")) +
        pw_plot_theme()
}

pw_dot_height <- function(n_rows, n_panels = 1L) min(40, 1.6 + 0.28 * n_rows + 0.35 * n_panels)

# ---- running enrichment -----------------------------------------------------------------------

# Running enrichment score of one gene set (fgsea's statistic, gseaParam 1): `statistic` is the
# ranking statistic in rank order, `hits` the ranks (1-based) of the set's genes. Between hits the
# score falls linearly, so the line is exact with the score just before each hit (bottoms, at
# x = hit - 1) and at it (tops, at x = hit), plus the two ends (0 at x = 0 and at x = n + 1, as
# fgsea::plotEnrichment draws it). es: the extreme value, as fgsea reports it.
pw_running_score <- function(statistic, hits) {
    hits <- sort(unique(hits))
    n <- length(statistic)
    k <- length(hits)
    weights <- abs(statistic[hits])
    total <- sum(weights)
    cumulative <- if (total == 0) seq_len(k) / k else cumsum(weights) / total
    tops <- cumulative - (hits - seq_len(k)) / (n - k)
    bottoms <- if (total == 0) tops - 1 / k else tops - weights / total
    top <- max(tops)
    bottom <- min(bottoms)
    es <- if (top > -bottom) top else if (top < -bottom) bottom else 0
    list(x = c(0, as.vector(rbind(hits - 1, hits)), n + 1), y = c(0, as.vector(rbind(bottoms, tops)), 0),
         hits = hits, tops = tops, bottoms = bottoms, es = es)
}

# Ranks of the members of every row of a members table in a ranking table: a named list (by
# gs_name) of integer vectors
pw_member_ranks <- function(ranking, members) {
    ids <- strsplit(ifelse(is.na(members[["gene_ids"]]), "", members[["gene_ids"]]), ",", fixed = TRUE)
    stats::setNames(lapply(ids, function(g) sort(stats::na.omit(match(g, ranking[["gene_id"]])))), members[["gs_name"]])
}

# Static running-enrichment curves (fgsea::plotEnrichment) of the sets of `members`, in its row
# order, one panel each, stacked with cowplot (returns the combined plot). `results`: the GSEA
# rows of these sets (gs_name, nes, padj) for the subtitles.
pw_gsea_curves <- function(ranking, members, results, db) {
    stats <- stats::setNames(ranking[["statistic"]], ranking[["gene_id"]])
    ids <- strsplit(members[["gene_ids"]], ",", fixed = TRUE)
    panels <- lapply(seq_len(nrow(members)), function(j) {
        set <- members[["gs_name"]][j]
        row <- results[match(set, results[["gs_name"]]), , drop = FALSE]
        fgsea::plotEnrichment(ids[[j]], stats) +
            ggplot2::labs(title = paste0(db, ": ", pw_short_label(set)),
                          subtitle = paste0("NES ", format(row[["nes"]], digits = 3), ", padj ", format(row[["padj"]], digits = 3))) +
            pw_plot_theme()
    })
    cowplot::plot_grid(plotlist = panels, ncol = 1)
}

# Interactive running-enrichment curve (plotly; returns the widget) of the sets of `members`,
# one at a time, chosen in a dropdown that names the set (first row first); a line between the
# dropdown and the plot gives NES, padj and the number of genes. Per set it stores only the
# score at the line's corners (pw_running_score, rounded to 5 decimals for display) and the
# rank of each member gene for its mark (hover: the rank); no per-gene text.
# `results`: the GSEA rows of these sets (gs_name, nes, padj).
pw_gsea_curves_plotly <- function(ranking, members, results, height = 480, font_family = NULL) {
    esc <- function(x) htmltools::htmlEscape(as.character(x))
    ranks <- pw_member_ranks(ranking, members)
    n <- nrow(ranking)
    labels <- pw_short_label(members[["gs_name"]])
    p <- plotly::plot_ly(height = height)
    notes <- list()
    guides <- list()
    for (j in seq_len(nrow(members))) {
        set <- members[["gs_name"]][j]
        curve <- pw_running_score(ranking[["statistic"]], ranks[[j]])
        row <- results[match(set, results[["gs_name"]]), , drop = FALSE]
        notes[[j]] <- list(list(text = paste0("NES ", format(row[["nes"]], digits = 3), ", padj ", format(row[["padj"]], digits = 3),
                                              ", ", length(curve[["hits"]]), " genes"),
                                xref = "paper", yref = "paper", x = 0, y = 1.02, xanchor = "left", yanchor = "bottom",
                                showarrow = FALSE, font = list(size = 13)))
        top <- round(max(curve[["tops"]]), 5)
        bottom <- round(min(curve[["bottoms"]]), 5)
        guides[[j]] <- list(
            list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = 0, y1 = 0, line = list(color = "#666666", width = 1)),
            list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = top, y1 = top, line = list(color = "#B2182B", width = 1, dash = "dash")),
            list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = bottom, y1 = bottom, line = list(color = "#B2182B", width = 1, dash = "dash")))
        hits <- curve[["hits"]]
        p <- plotly::add_trace(p, x = curve[["x"]], y = round(curve[["y"]], 5), type = "scatter", mode = "lines", name = esc(labels[j]),
                               line = list(color = "#2E8B57", width = 2), hoverinfo = "skip", showlegend = FALSE, visible = j == 1L)
        p <- plotly::add_trace(p, x = hits, y = rep(0, length(hits)), type = "scatter", mode = "markers", name = esc(labels[j]),
                               marker = list(symbol = "line-ns-open", size = 12, color = "#333333", line = list(width = 1)),
                               hovertemplate = paste0("rank %{x} of ", n, "<extra></extra>"), showlegend = FALSE, visible = j == 1L)
    }
    visible_of <- function(j) as.list(rep(seq_len(nrow(members)), each = 2L) == j)
    buttons <- lapply(seq_len(nrow(members)), function(j) {
        list(method = "update", label = esc(labels[j]),
             args = list(list(visible = visible_of(j)), list(annotations = notes[[j]], shapes = guides[[j]])))
    })
    p <- plotly::layout(p,
        annotations = if (length(notes)) notes[[1]] else list(),
        shapes = if (length(guides)) guides[[1]] else list(),
        xaxis = list(title = list(text = "rank"), zeroline = FALSE, range = c(0, n + 1)),
        yaxis = list(title = list(text = "running enrichment score"), zeroline = FALSE),
        paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
        font = if (is.null(font_family)) list(size = 13) else list(family = font_family, size = 13),
        margin = list(t = 100), hoverlabel = list(align = "left"),
        updatemenus = list(list(type = "dropdown", x = 0, xanchor = "left", y = 1.12, yanchor = "bottom", active = 0L,
                                buttons = buttons, font = list(color = "#0f344c"), bgcolor = "#f8f9fa", bordercolor = "#c8d0d8")))
    p <- plotly::config(p, displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d"),
                        toImageButtonOptions = list(format = "svg", filename = "gsea_curve"))
    p <- plotly::plotly_build(p)
    p[["x"]][["attrs"]] <- NULL
    p
}
