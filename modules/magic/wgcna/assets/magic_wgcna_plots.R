# magic_wgcna_plots.R: the figures of the WGCNA results. The WGCNA module sources this file and
# calls these functions for the figures it saves; stage notebooks source the same file and call
# the same functions on the bundle tables, so a figure is coded once.
#
# Every function takes its data and settings as arguments: it reads no variable of its caller,
# no option and no file, and writes nothing (graphical parameters set for a drawing are restored
# after it). Sourcing the file only defines the names below and loads no package; packages are
# reached with pkg::.
#
# Functions:
#   wgcna_draw_soft_threshold  scale-free fit and mean connectivity per soft-threshold power (base graphics)
#   wgcna_trait_matrix         module x trait matrix of one column of the module-trait table
#   wgcna_draw_module_trait    module-trait correlation heatmap (ComplexHeatmap)

WGCNA_RSQUARED_CUT <- 0.85

# Soft-threshold figure (base graphics; draws on the open device): `fit` is the soft-threshold
# table (columns power, sft_r2, slope, mean_k), `power` the chosen power, `power_source`
# scale_free_fit or fallback, `rsquared_cut` the R^2 cut drawn as a dashed line.
wgcna_draw_soft_threshold <- function(fit, power, power_source, rsquared_cut = WGCNA_RSQUARED_CUT) {
    old <- graphics::par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
    on.exit(graphics::par(old), add = TRUE)
    signed_r2 <- -sign(fit[["slope"]]) * fit[["sft_r2"]]
    chosen <- fit[["power"]] == power
    graphics::plot(fit[["power"]], signed_r2, type = "n", xlab = "Soft-threshold power",
                   ylab = "Scale-free fit, signed R^2", ylim = range(c(signed_r2, rsquared_cut, 0), na.rm = TRUE),
                   main = "Scale-free topology fit")
    graphics::abline(h = rsquared_cut, col = "#B2182B", lty = 2)
    graphics::text(fit[["power"]], signed_r2, labels = fit[["power"]], col = ifelse(chosen, "#B2182B", "grey20"), cex = 0.9)
    if (any(chosen)) graphics::points(fit[["power"]][chosen], signed_r2[chosen], cex = 2.6, col = "#B2182B", lwd = 1.5)
    graphics::mtext(paste0("chosen power ", power, if (power_source == "fallback") " (fallback)" else ""), side = 3, line = 0.2, cex = 0.8)
    graphics::plot(fit[["power"]], fit[["mean_k"]], type = "n", xlab = "Soft-threshold power",
                   ylab = "Mean connectivity", main = "Mean connectivity")
    graphics::text(fit[["power"]], fit[["mean_k"]], labels = fit[["power"]], col = ifelse(chosen, "#B2182B", "grey20"), cex = 0.9)
    if (any(chosen)) graphics::points(fit[["power"]][chosen], fit[["mean_k"]][chosen], cex = 2.6, col = "#B2182B", lwd = 1.5)
}

# One column (cor or pvalue) of the module-trait table (columns module, trait, cor, pvalue) as a
# module x trait matrix, modules and traits in their order of first appearance
wgcna_trait_matrix <- function(trait_table, column) {
    modules <- unique(trait_table[["module"]])
    traits <- unique(trait_table[["trait"]])
    out <- matrix(NA_real_, length(modules), length(traits), dimnames = list(modules, traits))
    out[cbind(match(trait_table[["module"]], modules), match(trait_table[["trait"]], traits))] <- as.numeric(trait_table[[column]])
    out
}

# Module-trait heatmap of the module-trait table (ComplexHeatmap; draws on the open device): the
# correlation as colour from -1 (blue) to 1 (red), each cell labelled with it and its p-value
wgcna_draw_module_trait <- function(trait_table) {
    cor_mat <- wgcna_trait_matrix(trait_table, "cor")
    p_mat <- wgcna_trait_matrix(trait_table, "pvalue")
    cell_text <- matrix(ifelse(is.na(cor_mat), "NA", paste0(formatC(cor_mat, format = "f", digits = 2), "\n(p ", formatC(p_mat, format = "g", digits = 2), ")")),
                        nrow = nrow(cor_mat))
    ht <- ComplexHeatmap::Heatmap(
        cor_mat, name = "correlation",
        col = circlize::colorRamp2(c(-1, 0, 1), c("#2166AC", "#F7F7F7", "#B2182B")),
        na_col = "grey85", cluster_rows = FALSE, cluster_columns = FALSE,
        row_names_side = "left", column_names_rot = 45,
        column_title = "Module-trait correlation (Pearson, eigengene against trait)",
        cell_fun = function(j, i, x, y, width, height, fill) {
            grid::grid.text(cell_text[i, j], x, y, gp = grid::gpar(fontsize = 8))
        })
    ComplexHeatmap::draw(ht, padding = grid::unit(c(2, 4, 2, 4), "mm"))
}
