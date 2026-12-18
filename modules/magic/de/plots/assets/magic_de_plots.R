# magic_de_plots.R: the figures of the differential-expression results. The DE_PLOTS module
# sources this file and calls these functions for every figure it saves; stage notebooks source
# the same file and call the same functions on the bundle tables, so a figure is coded once.
#
# Every function takes its data and settings as arguments: it reads no variable of its caller,
# no option and no file, and writes nothing. Sourcing the file only defines the names below and
# loads no package; packages are reached with pkg::. A ggplot2 function returns the plot object;
# a ComplexHeatmap function draws on the open device (each says which).
#
# Functions:
#   de_level_colours      colours of the levels of one metadata variable
#   de_column_annotation  ComplexHeatmap column annotation of the colour variables
#   de_is_deg             the DEG rule
#   de_prepare_results    a DESeq2 results table with the columns the figures use
#   de_compute_pca        PCA of the most variable genes of a matrix
#   de_pca_scores_table   sample coordinates of a PCA, as the bundle's scores table
#   de_pca_variance_table variance explained per component, as the bundle's variance table
#   de_pca_axis_titles    axis titles with the variance percentages
#   de_encircle           outline of one group of points (convex hull, padded, smoothed)
#   de_pca_outlines       the outline of every group of a PCA, from de_encircle
#   de_draw_pca           static PCA, optionally with group outlines (ggplot2)
#   de_pca_plotly         interactive PCA of one or more matrices (plotly)
#   de_volcano_frame      the genes of a volcano plot with their y values
#   de_draw_volcano       static volcano plot (ggplot2)
#   de_volcano_plotly     interactive volcano plot (plotly)
#   de_draw_distance      sample-distance heatmap (ComplexHeatmap)
#   de_draw_heatmap       row-scaled heatmap of selected genes (ComplexHeatmap)
#   de_draw_expression    box plots of normalized counts per group (ggplot2)
#   de_draw_venn          Venn diagram of DEG sets (ggplot2)
#   de_draw_upset         UpSet plot of DEG sets (UpSetR object; print draws it)
#   de_with_seed          evaluate an expression with a fixed seed, leaving the random state as found
#   de_repel_iterations   iteration bound of the label placing for a number of labels
#
# DEG rule: padj < alpha, log2FoldChange neither NA nor 0, and |log2FoldChange| >= lfc_threshold;
# up = DEG with log2FoldChange > 0, down = DEG with log2FoldChange < 0.

DE_PALETTES <- c("Dark2", "Set2", "Paired", "Set1", "Accent", "Set3")
DE_SHAPES <- c(16, 17, 15, 18, 8, 3, 4, 0, 1, 2, 5, 6)
DE_PLOTLY_SYMBOLS <- c("circle", "triangle-up", "square", "diamond", "asterisk-open", "cross-thin-open", "x-thin-open",
                       "square-open", "circle-open", "triangle-up-open", "diamond-open", "triangle-down-open")
DE_DIRECTION_COLOURS <- c(up = "#B2182B", down = "#2166AC", "not significant" = "grey70")

# Label placing (ggrepel) runs without its time limit, so the labels land in the same place on
# every run whatever the load of the machine. Its iterations are bounded by a fixed amount of
# work instead: each iteration compares every pair of labels, so n labels get
# floor(work / n^2) iterations, at most 10000 (ggrepel's default) and at least 1. With the
# default work of 1e8, up to 100 labels get the full 10000 iterations.
DE_REPEL_WORK <- 1e8
de_repel_iterations <- function(n_labels, work = DE_REPEL_WORK) {
    as.integer(max(1, min(10000, floor(work / max(1, n_labels)^2))))
}

# ---- colours ----------------------------------------------------------------------------------

# Colours of the levels of one metadata variable (levels in byte order): the RColorBrewer palette
# of the variable's position among the colour variables (NA counts as the first), stretched when
# there are more levels than palette colours. Returns a named character vector.
de_level_colours <- function(values, position = 1L, palettes = DE_PALETTES) {
    levels <- sort(unique(values), method = "radix")
    palette <- palettes[((if (is.na(position)) 1L else position) - 1L) %% length(palettes) + 1L]
    base <- RColorBrewer::brewer.pal(RColorBrewer::brewer.pal.info[palette, "maxcolors"], palette)
    colours <- if (length(levels) <= length(base)) base[seq_along(levels)] else grDevices::colorRampPalette(base)(length(levels))
    stats::setNames(colours, levels)
}

# ComplexHeatmap column annotation of the samples `columns` by the colour variables (NULL when
# there is none). `metadata` has a column `sample`.
de_column_annotation <- function(metadata, columns, color_by, palettes = DE_PALETTES) {
    if (length(color_by) == 0) return(NULL)
    frame <- metadata[match(columns, metadata[["sample"]]), color_by, drop = FALSE]
    colours <- lapply(seq_along(color_by), function(i) {
        de_level_colours(metadata[[color_by[i]]], i, palettes)[sort(unique(frame[[color_by[i]]]), method = "radix")]
    })
    names(colours) <- color_by
    ComplexHeatmap::HeatmapAnnotation(df = frame, col = colours, annotation_name_side = "right",
                                      annotation_name_gp = grid::gpar(fontsize = 10))
}

# ---- results tables ---------------------------------------------------------------------------

de_is_deg <- function(padj, lfc, alpha, lfc_threshold) {
    !is.na(padj) & padj < alpha & !is.na(lfc) & lfc != 0 & abs(lfc) >= lfc_threshold
}

# A DESeq2 results table (columns gene_id, gene_name, log2FoldChange, padj, as text or numbers)
# with the columns the figures use added: lfc and padj_num (numbers), is_deg; an empty or NA
# gene_name is replaced by the gene_id.
de_prepare_results <- function(res, alpha, lfc_threshold) {
    res[["lfc"]] <- suppressWarnings(as.numeric(res[["log2FoldChange"]]))
    res[["padj_num"]] <- suppressWarnings(as.numeric(res[["padj"]]))
    blank <- is.na(res[["gene_name"]]) | res[["gene_name"]] %in% c("", "NA")
    res[["gene_name"]][blank] <- res[["gene_id"]][blank]
    res[["is_deg"]] <- de_is_deg(res[["padj_num"]], res[["lfc"]], alpha, lfc_threshold)
    res
}

# ---- PCA --------------------------------------------------------------------------------------

# PCA of the n_top most variable genes (rows; ties by row name), centred, not scaled.
# Returns list(scores = sample x component matrix, percent = variance explained, n_genes).
de_compute_pca <- function(mat, n_top = 500L) {
    variances <- apply(mat, 1, stats::var)
    top <- order(-variances, rownames(mat), method = "radix")[seq_len(min(n_top, nrow(mat)))]
    pca <- stats::prcomp(t(mat[top, , drop = FALSE]), center = TRUE, scale. = FALSE)
    total <- sum(pca[["sdev"]]^2)
    percent <- if (total > 0) pca[["sdev"]]^2 / total * 100 else rep(0, length(pca[["sdev"]]))
    list(scores = pca[["x"]], percent = percent, n_genes = length(top))
}

# The scores table of the bundle: column sample, then PC1 to PC<k> (k at most max_components)
de_pca_scores_table <- function(result, max_components = 10L) {
    k <- min(max_components, ncol(result[["scores"]]))
    scores <- data.frame(sample = rownames(result[["scores"]]), result[["scores"]][, seq_len(k), drop = FALSE], check.names = FALSE)
    names(scores) <- c("sample", paste0("PC", seq_len(k)))
    scores
}

# The variance table of the bundle: columns component, variance_percent
de_pca_variance_table <- function(result) {
    data.frame(component = paste0("PC", seq_along(result[["percent"]])), variance_percent = result[["percent"]])
}

de_pca_axis_titles <- function(percent) {
    c(x = sprintf("PC1 (%.1f%% of variance)", percent[1]),
      y = sprintf("PC2 (%.1f%% of variance)", if (length(percent) >= 2) percent[2] else 0))
}

# Outline of one group of points in the manner of PCAtools' encircle (ggalt::geom_encircle), in
# axis-relative units (x / rx, y / ry): a circle of radius pad around every point, a point beyond
# the middle of every hull edge (pushed out by pad plus a share of the edge length, so long edges
# bulge), the convex hull of all of these, then Chaikin corner cutting (a quadratic B-spline:
# smooth, never overshoots, still encloses every point). One point gives a circle, two points an
# oval around both. Returns list(x, y), a closed polygon in data units.
de_encircle <- function(x, y, rx, ry, pad = 0.06, bulge = 0.12, rounds = 4L) {
    u <- x / rx; v <- y / ry
    cu <- mean(u); cv <- mean(v)
    a <- seq(0, 2 * pi, length.out = 17L)[-17L]
    cand <- cbind(as.vector(outer(pad * cos(a), u, "+")), as.vector(outer(pad * sin(a), v, "+")))
    if (length(u) >= 2L) {
        h <- if (length(u) >= 3L) grDevices::chull(u, v) else c(1L, 2L)
        for (i in seq_along(h)) {
            j <- h[if (i == length(h)) 1L else i + 1L]
            e <- c(u[j] - u[h[i]], v[j] - v[h[i]])
            len <- sqrt(sum(e^2))
            if (len < 1e-12) next
            nrm <- c(e[2], -e[1]) / len
            mid <- c((u[h[i]] + u[j]) / 2, (v[h[i]] + v[j]) / 2)
            for (sgn in if (length(h) == 2L) c(-1, 1) else (if (sum(nrm * (mid - c(cu, cv))) < 0) -1 else 1))
                cand <- rbind(cand, mid + sgn * (pad + bulge * len) * nrm)
        }
    }
    poly <- cand[grDevices::chull(cand[, 1], cand[, 2]), , drop = FALSE]
    for (r in seq_len(rounds)) {
        nxt <- poly[c(2:nrow(poly), 1L), , drop = FALSE]
        poly <- rbind(0.75 * poly + 0.25 * nxt, 0.25 * poly + 0.75 * nxt)[as.vector(rbind(seq_len(nrow(poly)), nrow(poly) + seq_len(nrow(poly)))), , drop = FALSE]
    }
    poly <- rbind(poly, poly[1, ])
    list(x = signif(poly[, 1] * rx, 5L), y = signif(poly[, 2] * ry, 5L))
}

# The outline of every group of a PCA: `pc1`, `pc2` are the coordinates of all samples, `groups`
# their group values. The axis-relative units are the ranges over all samples, so the static and
# the interactive figure get the same outlines. Returns a data frame with columns group, x, y
# (groups in byte order, each a closed polygon).
de_pca_outlines <- function(pc1, pc2, groups) {
    rx <- max(diff(range(pc1)), 1e-9)
    ry <- max(diff(range(pc2)), 1e-9)
    parts <- lapply(sort(unique(groups), method = "radix"), function(g) {
        sel <- which(groups == g)
        curve <- de_encircle(pc1[sel], pc2[sel], rx, ry)
        data.frame(group = rep(g, length(curve[["x"]])), x = curve[["x"]], y = curve[["y"]])
    })
    do.call(rbind, c(parts, list(data.frame(group = character(0), x = numeric(0), y = numeric(0)))))
}

# Static PCA (ggplot2; returns the plot). `scores`: the scores table (columns sample, PC1 and, when
# there is more than one component, PC2); `percent`: variance explained per component. Points are
# coloured by the first colour variable and shaped by the second; sample labels up to 30 samples,
# placed with `seed`.
# With outlines = TRUE and a colour variable, every group of the colour variable is outlined in
# its colour under the points; without a colour variable nothing is outlined.
de_draw_pca <- function(scores, percent, title, metadata, color_by = character(0), outlines = TRUE, palettes = DE_PALETTES,
                        seed = 42L) {
    pc2 <- if ("PC2" %in% names(scores)) scores[["PC2"]] else rep(0, nrow(scores))
    df <- data.frame(sample = scores[["sample"]], PC1 = scores[["PC1"]], PC2 = pc2)
    if (length(color_by) >= 1) {
        df[["colour"]] <- factor(metadata[[color_by[1]]][match(df[["sample"]], metadata[["sample"]])],
                                 levels = sort(unique(metadata[[color_by[1]]]), method = "radix"))
    }
    if (length(color_by) >= 2) {
        shape_levels <- sort(unique(metadata[[color_by[2]]]), method = "radix")
        df[["shape"]] <- factor(metadata[[color_by[2]]][match(df[["sample"]], metadata[["sample"]])], levels = shape_levels)
    }
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["PC1"]], y = .data[["PC2"]]))
    if (outlines && length(color_by) >= 1) {
        colours <- de_level_colours(metadata[[color_by[1]]], 1L, palettes)
        shapes <- de_pca_outlines(df[["PC1"]], df[["PC2"]], as.character(df[["colour"]]))
        for (g in unique(shapes[["group"]])) {
            p <- p + ggplot2::geom_polygon(data = shapes[shapes[["group"]] == g, , drop = FALSE],
                                           mapping = ggplot2::aes(x = .data[["x"]], y = .data[["y"]]), inherit.aes = FALSE,
                                           fill = colours[[g]], colour = colours[[g]], alpha = 0.15, linewidth = 0.5)
        }
    }
    point_aes <- if (length(color_by) >= 2) ggplot2::aes(colour = .data[["colour"]], shape = .data[["shape"]]) else
        if (length(color_by) == 1) ggplot2::aes(colour = .data[["colour"]]) else ggplot2::aes()
    p <- p + ggplot2::geom_point(point_aes, size = 3.5)
    if (length(color_by) >= 1) p <- p + ggplot2::scale_colour_manual(values = de_level_colours(metadata[[color_by[1]]], 1L, palettes), name = color_by[1], drop = TRUE)
    if (length(color_by) >= 2) p <- p + ggplot2::scale_shape_manual(values = rep(DE_SHAPES, length.out = length(shape_levels)), name = color_by[2], drop = TRUE)
    if (nrow(df) <= 30) {
        p <- p + ggrepel::geom_text_repel(ggplot2::aes(label = .data[["sample"]]), size = 3.2, seed = seed, max.overlaps = Inf,
                                          box.padding = 0.4, min.segment.length = 0,
                                          max.time = Inf, max.iter = de_repel_iterations(nrow(df)))
    }
    axis <- de_pca_axis_titles(percent)
    p + ggplot2::labs(title = title, x = axis[["x"]], y = axis[["y"]]) +
        ggplot2::theme_bw(base_size = 12) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
}

# Interactive PCA (plotly; returns the widget). `sets`: a named list of PCA results, each
# list(scores = scores table, percent = variance explained), the first shown first; `labels`:
# button text per set (default: the names). Hover shows the sample and up to six metadata
# columns. Controls in two rows: the first chooses the matrix (only when there are several),
# the second switches the sample labels and the group outlines (on when outlines = TRUE). The
# outlines are those of de_pca_outlines, as in the static figure.
de_pca_plotly <- function(sets, metadata, color_by = character(0), labels = NULL, outlines = TRUE,
                          palettes = DE_PALETTES, height = 560, font_family = NULL) {
    esc <- function(x) htmltools::htmlEscape(as.character(x))
    group_var <- if (length(color_by) >= 1) color_by[1] else NULL
    shape_var <- if (length(color_by) >= 2) color_by[2] else NULL
    meta_of <- function(samples, col) if (is.null(col)) rep("all samples", length(samples)) else metadata[[col]][match(samples, metadata[["sample"]])]
    groups <- sort(unique(unlist(lapply(sets, function(s) meta_of(s[["scores"]][["sample"]], group_var)))), method = "radix")
    colours <- if (is.null(group_var)) stats::setNames(de_level_colours("all samples", 1L, palettes)[[1]], groups) else
        de_level_colours(metadata[[group_var]], 1L, palettes)
    shapes <- NULL
    if (!is.null(shape_var)) {
        levels <- sort(unique(metadata[[shape_var]]), method = "radix")
        shapes <- stats::setNames(rep(DE_PLOTLY_SYMBOLS, length.out = length(levels)), levels)
    }
    hover_cols <- utils::head(setdiff(names(metadata), "sample"), 6L)
    if (is.null(labels)) labels <- stats::setNames(names(sets), names(sets))
    rgba <- function(hex, alpha) { v <- grDevices::col2rgb(hex); sprintf("rgba(%d,%d,%d,%.2f)", v[1], v[2], v[3], alpha) }
    p <- plotly::plot_ly(height = height)
    role <- character(0)
    matrix_of <- character(0)
    first <- names(sets)[1]
    for (m in names(sets)) {
        sc <- sets[[m]][["scores"]]
        pc1 <- sc[["PC1"]]
        pc2 <- if ("PC2" %in% names(sc)) sc[["PC2"]] else rep(0, nrow(sc))
        grp <- meta_of(sc[["sample"]], group_var)
        hulls <- if (is.null(group_var)) NULL else de_pca_outlines(pc1, pc2, grp)
        for (g in groups) {
            sel <- which(grp == g)
            if (length(sel) == 0) next
            if (!is.null(hulls)) {
                curve <- hulls[hulls[["group"]] == g, , drop = FALSE]
                p <- plotly::add_trace(p, x = curve[["x"]], y = curve[["y"]], type = "scatter", mode = "lines", fill = "toself",
                                       fillcolor = rgba(colours[[g]], 0.15), line = list(color = colours[[g]], width = 1.5),
                                       name = esc(g), legendgroup = esc(g), showlegend = FALSE, hoverinfo = "skip",
                                       visible = identical(m, first), opacity = if (outlines) 1 else 0)
                role <- c(role, "hull")
                matrix_of <- c(matrix_of, m)
            }
            hover <- vapply(sel, function(i) {
                extra <- vapply(hover_cols, function(col) paste0(esc(col), ": ", esc(metadata[[col]][match(sc[["sample"]][i], metadata[["sample"]])])), "")
                paste(c(paste0("<b>", esc(sc[["sample"]][i]), "</b>"), extra, sprintf("PC1 %.3g, PC2 %.3g", pc1[i], pc2[i])), collapse = "<br>")
            }, "")
            marker <- list(color = colours[[g]], size = 11, line = list(width = 1, color = "rgba(255,255,255,0.8)"))
            if (!is.null(shapes)) marker[["symbol"]] <- unname(shapes[metadata[[shape_var]][match(sc[["sample"]][sel], metadata[["sample"]])]])
            p <- plotly::add_trace(p, x = pc1[sel], y = pc2[sel], type = "scatter", mode = "markers",
                                   name = esc(g), legendgroup = esc(g), text = esc(sc[["sample"]][sel]), textposition = "top center",
                                   hovertext = hover, hoverinfo = "text", marker = marker, visible = identical(m, first), cliponaxis = FALSE)
            role <- c(role, "points")
            matrix_of <- c(matrix_of, m)
        }
    }
    axis <- lapply(sets, function(s) de_pca_axis_titles(s[["percent"]]))
    axis_layout <- function(m) list(xaxis = list(title = list(text = axis[[m]][["x"]]), zeroline = FALSE, autorange = TRUE),
                                    yaxis = list(title = list(text = axis[[m]][["y"]]), zeroline = FALSE, autorange = TRUE))
    button_style <- list(font = list(color = "#0f344c"), bgcolor = "#f8f9fa", bordercolor = "#c8d0d8")
    points_idx <- as.list(which(role == "points") - 1L)
    hull_idx <- as.list(which(role == "hull") - 1L)
    row_two_y <- if (length(sets) > 1) 1.08 else 1.16
    menus <- list()
    if (length(sets) > 1) {
        matrix_buttons <- lapply(names(sets), function(m) {
            list(method = "update", label = esc(labels[[m]]), args = list(list(visible = as.list(matrix_of == m)), axis_layout(m)))
        })
        menus <- c(menus, list(c(list(type = "buttons", direction = "right", x = 0, xanchor = "left", y = 1.24, yanchor = "bottom",
                                      showactive = TRUE, active = 0L, buttons = matrix_buttons, pad = list(r = 4, t = 0, b = 0)), button_style)))
    }
    # toggle buttons: `args` applies when the button is switched on, `args2` when it is switched off
    menus <- c(menus, list(c(list(type = "buttons", direction = "right", x = 0, xanchor = "left", y = row_two_y, yanchor = "bottom",
                                  showactive = TRUE, active = -1L, pad = list(r = 4, t = 0, b = 0),
                                  buttons = list(list(method = "restyle", label = "Sample labels",
                                                      args = list(list(mode = "markers+text"), points_idx),
                                                      args2 = list(list(mode = "markers"), points_idx)))), button_style)))
    if (length(hull_idx) > 0) {
        menus <- c(menus, list(c(list(type = "buttons", direction = "right", x = 1, xanchor = "right", y = row_two_y, yanchor = "bottom",
                                      showactive = TRUE, active = if (outlines) 0L else -1L, pad = list(r = 0, t = 0, b = 0),
                                      buttons = list(list(method = "restyle", label = "Group outlines",
                                                          args = list(list(opacity = 1), hull_idx),
                                                          args2 = list(list(opacity = 0), hull_idx)))), button_style)))
    }
    p <- plotly::layout(p,
        xaxis = axis_layout(first)[["xaxis"]], yaxis = axis_layout(first)[["yaxis"]],
        legend = list(title = list(text = if (is.null(group_var)) "" else esc(group_var))),
        paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
        font = if (is.null(font_family)) list(size = 14) else list(family = font_family, size = 14),
        margin = list(t = if (length(sets) > 1) 110 else 70), hoverlabel = list(align = "left"),
        updatemenus = menus)
    p <- plotly::config(p, displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d"),
                        toImageButtonOptions = list(format = "svg", filename = "pca"))
    p <- plotly::plotly_build(p)
    p[["x"]][["attrs"]] <- NULL
    p
}

# ---- volcano ----------------------------------------------------------------------------------

# The genes of a volcano plot (a prepared results table): those with an adjusted p-value and a
# fold change, with y = -log10 padj (a padj of 0 is raised to the smallest positive padj)
de_volcano_frame <- function(res) {
    df <- res[!is.na(res[["padj_num"]]) & !is.na(res[["lfc"]]), , drop = FALSE]
    positive <- df[["padj_num"]][df[["padj_num"]] > 0]
    floor_value <- if (length(positive) > 0) min(positive) else 1e-300
    df[["y"]] <- -log10(pmax(df[["padj_num"]], floor_value))
    df
}

# Static volcano plot of a prepared results table (ggplot2; returns the plot): unshrunk log2 fold
# change against -log10 padj, every gene with a padj; the genes of `label_ids` labelled by name,
# the labels placed with `seed`.
de_draw_volcano <- function(res, cid, label_ids, alpha, lfc_threshold, colours = DE_DIRECTION_COLOURS, seed = 42L) {
    df <- de_volcano_frame(res)
    df[["class"]] <- factor(ifelse(df[["is_deg"]] & df[["lfc"]] > 0, "up", ifelse(df[["is_deg"]] & df[["lfc"]] < 0, "down", "not significant")),
                            levels = c("up", "down", "not significant"))
    span <- if (nrow(df) > 0) max(abs(df[["lfc"]])) * 1.08 else 1
    if (!is.finite(span) || span == 0) span <- 1
    top_y <- if (nrow(df) > 0) max(df[["y"]], -log10(alpha)) * 1.08 else -log10(alpha) * 1.5
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["lfc"]], y = .data[["y"]])) +
        ggplot2::geom_point(ggplot2::aes(colour = .data[["class"]]), size = 1.4, alpha = 0.8, show.legend = TRUE) +
        ggplot2::scale_colour_manual(values = colours, drop = FALSE, name = NULL) +
        ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1))) +
        ggplot2::geom_hline(yintercept = -log10(alpha), linetype = "dashed", colour = "grey40")
    # fold-change lines only for a positive threshold (with 0 there is no fold-change cut-off)
    if (lfc_threshold > 0) p <- p + ggplot2::geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dashed", colour = "grey40")
    p <- p +
        ggplot2::coord_cartesian(xlim = c(-span, span), ylim = c(0, top_y)) +
        ggplot2::labs(title = paste0("Volcano: ", cid), x = "log2 fold change (unshrunk)", y = "-log10 adjusted p-value") +
        ggplot2::theme_bw(base_size = 12) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"), legend.position = "top")
    labelled <- df[df[["gene_id"]] %in% label_ids, , drop = FALSE]
    if (nrow(labelled) > 0) {
        p <- p + ggrepel::geom_text_repel(data = labelled, ggplot2::aes(label = .data[["gene_name"]]), size = 3, seed = seed,
                                          max.overlaps = Inf, min.segment.length = 0, box.padding = 0.35,
                                          max.time = Inf, max.iter = de_repel_iterations(nrow(labelled)))
    }
    if (nrow(df) == 0) p <- p + ggplot2::annotate("text", x = 0, y = top_y / 2, label = "no gene with an adjusted p-value")
    p
}

# Evaluate `expr` with the random state set by set.seed(seed) under R's default generator kinds,
# then restore the caller's random state (and generator kinds) as found
de_with_seed <- function(seed, expr) {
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

# Interactive volcano plot of a prepared results table (plotly; returns the widget). Every DEG is
# drawn, and of the other genes at most `background_points`: a sample that depends only on the
# input and `seed` (the caller's random state is left as found). No gene is labelled; the hover
# text gives gene name, log2 fold change and adjusted p-value.
de_volcano_plotly <- function(res, cid, alpha, lfc_threshold, background_points = 2000L, seed = 42L,
                              colours = DE_DIRECTION_COLOURS, height = 520, font_family = NULL) {
    esc <- function(x) htmltools::htmlEscape(as.character(x))
    df <- de_volcano_frame(res)
    df[["class"]] <- ifelse(df[["is_deg"]] & df[["lfc"]] > 0, "up", ifelse(df[["is_deg"]] & df[["lfc"]] < 0, "down", "not significant"))
    rest <- which(!df[["is_deg"]])
    if (length(rest) > background_points) rest <- sort(de_with_seed(seed, sample(rest, background_points)))
    shown <- df[sort(c(which(df[["is_deg"]]), rest)), , drop = FALSE]
    shown[["hover"]] <- sprintf("<b>%s</b><br>log2 fold change %.3g<br>adjusted p-value %.3g", esc(shown[["gene_name"]]), shown[["lfc"]], shown[["padj_num"]])
    p <- plotly::plot_ly(height = height)
    for (k in c("up", "down", "not significant")) {
        s <- shown[shown[["class"]] == k, , drop = FALSE]
        p <- plotly::add_trace(p, x = s[["lfc"]], y = s[["y"]], type = "scatter", mode = "markers", name = k,
                               marker = list(color = grDevices::rgb(t(grDevices::col2rgb(colours[[k]])), maxColorValue = 255),
                                             size = 5, opacity = if (k == "not significant") 0.5 else 0.8),
                               hovertext = s[["hover"]], hoverinfo = "text")
    }
    lines <- list(list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = -log10(alpha), y1 = -log10(alpha),
                       line = list(dash = "dash", color = "grey", width = 1)))
    if (lfc_threshold > 0) {
        for (v in c(-lfc_threshold, lfc_threshold)) {
            lines <- c(lines, list(list(type = "line", yref = "paper", y0 = 0, y1 = 1, x0 = v, x1 = v, line = list(dash = "dash", color = "grey", width = 1))))
        }
    }
    p <- plotly::layout(p, title = list(text = paste0("Volcano: ", esc(cid)), x = 0),
                        xaxis = list(title = list(text = "log2 fold change (unshrunk)"), zeroline = FALSE),
                        yaxis = list(title = list(text = "-log10 adjusted p-value"), zeroline = FALSE),
                        shapes = lines, legend = list(orientation = "h", y = -0.15),
                        paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
                        font = if (is.null(font_family)) list(size = 13) else list(family = font_family, size = 13),
                        margin = list(t = 50), hoverlabel = list(align = "left"))
    p <- plotly::config(p, displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d"),
                        toImageButtonOptions = list(format = "svg", filename = paste0("volcano_", cid)))
    p <- plotly::plotly_build(p)
    p[["x"]][["attrs"]] <- NULL
    attr(p, "magic_shown") <- nrow(shown)
    attr(p, "magic_hidden") <- nrow(df) - nrow(shown)
    p
}

# ---- heatmaps and box plots -------------------------------------------------------------------

# Sample-distance heatmap (ComplexHeatmap; draws on the open device): Euclidean distances between
# the columns of `mat`, rows and columns clustered
de_draw_distance <- function(mat, annotation = NULL) {
    d <- stats::dist(t(mat))
    dm <- as.matrix(d)
    top_value <- if (max(dm) > 0) max(dm) else 1
    clustering <- stats::hclust(d)
    ht <- ComplexHeatmap::Heatmap(
        dm, name = "distance",
        col = circlize::colorRamp2(c(0, top_value), c("#08306B", "#F7FBFF")),
        cluster_rows = clustering, cluster_columns = clustering,
        top_annotation = annotation,
        column_title = "Sample distances (Euclidean, VST)",
        row_names_gp = grid::gpar(fontsize = 9), column_names_gp = grid::gpar(fontsize = 9),
        use_raster = FALSE)
    ComplexHeatmap::draw(ht, merge_legend = TRUE)
}

# Row-centred and scaled values of the rows `genes` and columns `samples` of `mat`, labelled by
# `labels` (ComplexHeatmap; draws on the open device)
de_draw_heatmap <- function(mat, genes, samples, labels, title, annotation = NULL) {
    z <- mat[genes, samples, drop = FALSE]
    z <- t(scale(t(z)))
    z[!is.finite(z)] <- 0
    ht <- ComplexHeatmap::Heatmap(
        z, name = "row z-score",
        col = circlize::colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B")),
        cluster_rows = length(genes) > 1, cluster_columns = length(samples) > 1,
        row_labels = labels, top_annotation = annotation,
        column_title = title,
        row_names_gp = grid::gpar(fontsize = 9), column_names_gp = grid::gpar(fontsize = 9),
        use_raster = FALSE)
    ComplexHeatmap::draw(ht, merge_legend = TRUE)
}

# Box plots of normalized counts (ggplot2; returns the plot): `values` genes x samples (row names
# gene IDs), `labels` gene names (a name used twice gets its gene ID added), `group` the group of
# each sample (a factor), `colours` per group level. One panel per gene, five per row, log10
# scale with the pseudocount added; box-and-whisker per group (quartiles, median, whiskers to
# 1.5 x IQR) without outlier points, every sample as a jittered point (jitter drawn with `seed`).
de_draw_expression <- function(values, labels, group, variable, colours, title, pseudocount = 0.5, seed = 42L) {
    genes <- rownames(values)
    duplicated_label <- labels %in% labels[duplicated(labels)]
    labels[duplicated_label] <- paste0(labels[duplicated_label], " (", genes[duplicated_label], ")")
    df <- data.frame(
        panel = factor(rep(labels, times = ncol(values)), levels = labels),
        sample = rep(colnames(values), each = length(genes)),
        group = rep(group, each = length(genes)),
        value = as.vector(values) + pseudocount)
    ggplot2::ggplot(df, ggplot2::aes(x = .data[["group"]], y = .data[["value"]], colour = .data[["group"]])) +
        ggplot2::geom_boxplot(ggplot2::aes(fill = .data[["group"]]), outlier.shape = NA, width = 0.6, alpha = 0.2, linewidth = 0.5) +
        ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.15, height = 0, seed = seed), size = 2) +
        ggplot2::scale_colour_manual(values = colours, name = variable, drop = FALSE) +
        ggplot2::scale_fill_manual(values = colours, name = variable, drop = FALSE) +
        ggplot2::scale_y_log10() +
        ggplot2::facet_wrap(~ panel, ncol = 5, scales = "free_y") +
        ggplot2::labs(title = title, x = variable, y = paste0("normalized count + ", pseudocount, " (log10 scale)")) +
        ggplot2::theme_bw(base_size = 10) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"), axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
                       legend.position = "none")
}

# ---- across contrasts -------------------------------------------------------------------------

# Venn diagram of 2 to 4 named DEG sets (ggplot2; returns the plot)
de_draw_venn <- function(sets) {
    ggVennDiagram::ggVennDiagram(unname(sets), category.names = names(sets), set_size = 3.6, label_size = 3.6) +
        ggplot2::scale_fill_gradient(low = "#F4FAFE", high = "#4981BF") +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.25)) +
        ggplot2::labs(title = "DEG overlap") +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"), plot.title.position = "plot",
                       plot.margin = ggplot2::margin(12, 24, 12, 24))
}

# UpSet plot of two or more named DEG sets (returns the UpSetR object; printing it draws it)
de_draw_upset <- function(sets) {
    UpSetR::upset(UpSetR::fromList(sets), nsets = length(sets), nintersects = NA,
                  order.by = "freq", sets = rev(names(sets)), keep.order = TRUE,
                  text.scale = 1.3, mainbar.y.label = "DEGs in intersection", sets.x.label = "DEGs per contrast")
}
