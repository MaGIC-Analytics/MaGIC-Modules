# magic_gsva_plots.R: the figure of the GSVA results. The GSVA module sources this file and calls
# these functions for the heatmaps it saves; stage notebooks source the same file and call the
# same functions on the bundle tables, so a figure is coded once.
#
# Every function takes its data and settings as arguments: it reads no variable of its caller,
# no option and no file, and writes nothing. Sourcing the file only defines the names below and
# loads no package; packages are reached with pkg::.
#
# Functions:
#   gsva_annotation_columns  the metadata columns the heatmap annotates (2 to 8 levels, at most 4)
#   gsva_top_sets            the most variable gene sets of a scores table, as a matrix
#   gsva_draw_heatmap        row-scaled heatmap of the most variable sets (ComplexHeatmap)

GSVA_ANNOTATION_PALETTES <- c("Dark 3", "Set 2", "Warm", "Cold")

# The metadata columns (other than sample) with 2 to 8 distinct values, condition first, at most 4
gsva_annotation_columns <- function(metadata) {
    cols <- setdiff(names(metadata), "sample")
    cols <- cols[vapply(cols, function(cl) { n <- length(unique(metadata[[cl]])); n >= 2 && n <= 8 }, logical(1))]
    if ("condition" %in% cols) cols <- c("condition", setdiff(cols, "condition"))
    utils::head(cols, 4)
}

# The n most variable sets (ties by name) of a scores table (column gs_name, then one column per
# sample), as a matrix with set names as row names, in that order
gsva_top_sets <- function(scores, n = 50L) {
    mat <- as.matrix(scores[, setdiff(names(scores), "gs_name"), drop = FALSE])
    rownames(mat) <- scores[["gs_name"]]
    v <- apply(mat, 1, stats::var)
    mat[order(-v, rownames(mat), method = "radix", na.last = TRUE)[seq_len(min(n, nrow(mat)))], , drop = FALSE]
}

# Heatmap of the row-scaled scores of the n most variable sets of a scores table, samples in table
# order, annotated by gsva_annotation_columns of `metadata` (column sample) (ComplexHeatmap; draws
# on the open device). `method`: gsva or ssgsea; `key`: the database key for the title.
gsva_draw_heatmap <- function(scores, metadata, method, key, n = 50L) {
    top <- gsva_top_sets(scores, n)
    z <- t(scale(t(top)))
    z[!is.finite(z)] <- 0
    meta <- metadata[match(colnames(top), metadata[["sample"]]), , drop = FALSE]
    ann <- gsva_annotation_columns(meta)
    top_annotation <- NULL
    if (length(ann) > 0) {
        df <- data.frame(meta[, ann, drop = FALSE], check.names = FALSE)
        colours <- stats::setNames(lapply(seq_along(ann), function(i) {
            lv <- sort(unique(df[[ann[i]]]), method = "radix")
            stats::setNames(grDevices::hcl.colors(max(length(lv), 2L), GSVA_ANNOTATION_PALETTES[i])[seq_along(lv)], lv)
        }), ann)
        top_annotation <- ComplexHeatmap::HeatmapAnnotation(df = df, col = colours, annotation_name_side = "left")
    }
    ht <- ComplexHeatmap::Heatmap(
        z, name = "row z-score",
        col = circlize::colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B")),
        top_annotation = top_annotation, cluster_columns = FALSE, cluster_rows = nrow(z) > 1,
        row_names_gp = grid::gpar(fontsize = 7), column_names_gp = grid::gpar(fontsize = 8),
        column_title = paste0(if (method == "gsva") "GSVA" else "ssGSEA", " scores (", key, "), ", nrow(z), " most variable sets"))
    ComplexHeatmap::draw(ht, merge_legends = TRUE, padding = grid::unit(c(2, 18, 2, 2), "mm"))
}
