#!/usr/bin/env Rscript

# WGCNA (magic): VST matrix and sample metadata to one bundle directory <prefix>.wgcna/ with
# co-expression modules (signed hybrid network) and their correlation with sample traits
# (PLAN.md 6.7, 7.5, 14.7, 14.8 item 6; task 06 brief sections 4 and 5 item 6).
#
# Nextflow renders this file as a template before R runs it: this script therefore uses no
# dollar sign and no backslash of its own. Tab, newline and the regex end anchor come from
# intToUtf8().

invisible(Sys.setlocale("LC_COLLATE", "C"))
set.seed(1)
options(warn = 1, stringsAsFactors = FALSE)

suppressPackageStartupMessages({
    library(optparse)
    library(jsonlite)
})

TAB    <- intToUtf8(9L)
NL     <- intToUtf8(10L)
DOLLAR <- intToUtf8(36L)

# Fixed network settings (PLAN.md 14.8 item 6; not options)
NETWORK_TYPE     <- "signed hybrid"
TOM_TYPE         <- "signed"
RSQUARED_CUT     <- 0.85
MIN_MODULE_SIZE  <- 30L
MERGE_CUT_HEIGHT <- 0.25
DEEP_SPLIT       <- 2L
POWER_VECTOR     <- c(1:10, seq(12, 20, 2))
MIN_GENES        <- 50L
SAMPLE_FLOOR     <- 4L    # WGCNA's own checks reject fewer samples
MAX_TRAIT_LEVELS <- 10L

# WGCNA FAQ fallback powers for unsigned and signed hybrid networks, by sample count
fallback_power <- function(n) if (n < 20) 9L else if (n <= 30) 8L else if (n <= 40) 7L else 6L

# ---------------------------------------------------------------------------------------------
# Values from Nextflow
# ---------------------------------------------------------------------------------------------
nf_text <- function(x) if (is.null(x) || length(x) == 0 || x %in% c("", "null", "[]")) "" else x

prefix <- nf_text("${task.ext.prefix}")
if (prefix == "") prefix <- "${meta.id}"
analysis_id   <- "${meta.id}"
process_name  <- "${task.process}"
vst_file      <- nf_text("${vst}")
metadata_file <- nf_text("${sample_metadata}")
cpus          <- suppressWarnings(as.integer(nf_text("${task.cpus}")))
args_text     <- nf_text(r"---(${task.ext.args})---")
if (is.na(cpus) || cpus < 1L) cpus <- 1L

# ---------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------
input_error <- function(...) {
    cat("WGCNA error: ", ..., NL, sep = "", file = stderr())
    quit(save = "no", status = 1)
}
log_out <- function(...) cat("[wgcna] ", ..., NL, sep = "")

full_match <- function(pattern, x) grepl(paste0("^(?:", pattern, ")", DOLLAR), x, perl = TRUE)
c_sort  <- function(x) sort(x, method = "radix")
c_order <- function(...) order(..., method = "radix", na.last = TRUE)
sig6 <- function(x) signif(x, 6)

# ---------------------------------------------------------------------------------------------
# Options (ext.args): --key value pairs
# ---------------------------------------------------------------------------------------------
tokens <- if (args_text == "") character(0) else strsplit(trimws(args_text), "[[:space:]]+")[[1]]
option_list <- list(
    make_option("--min_samples",   type = "character", default = "12"),
    make_option("--top_var_genes", type = "character", default = "5000"),
    make_option("--traits",        type = "character", default = NA_character_)
)
parsed <- tryCatch(
    parse_args(OptionParser(option_list = option_list, add_help_option = FALSE),
               args = tokens, positional_arguments = TRUE),
    error = function(e) input_error("cannot parse ext.args '", args_text, "': ", trimws(conditionMessage(e)))
)
if (length(parsed[["args"]]) > 0) {
    input_error("unexpected value(s) in ext.args: ", paste(parsed[["args"]], collapse = ", "),
                " (options are --key value pairs)")
}
opt <- parsed[["options"]]
parse_integer <- function(name, lower) {
    text <- opt[[name]]
    if (!full_match("[0-9]+", text) || as.numeric(text) < lower || as.numeric(text) > .Machine[["integer.max"]]) {
        input_error("--", name, " must be an integer >= ", lower, "; got '", text, "'")
    }
    as.integer(text)
}
min_samples   <- parse_integer("min_samples", 1L)
top_var_genes <- parse_integer("top_var_genes", 1L)
traits_text   <- opt[["traits"]]

# ---------------------------------------------------------------------------------------------
# Inputs: VST matrix (PLAN.md 6.1) and sample metadata (PLAN.md 6.6)
# ---------------------------------------------------------------------------------------------
read_tsv_chr <- function(path, what) {
    if (path == "") input_error("no ", what, " file was given")
    tryCatch(
        utils::read.delim(path, header = TRUE, sep = TAB, quote = "", comment.char = "",
                          colClasses = "character", na.strings = character(0), check.names = FALSE),
        error = function(e) input_error("cannot read the ", what, " file '", basename(path), "': ", conditionMessage(e))
    )
}
vst_df <- read_tsv_chr(vst_file, "VST matrix")
for (col in c("gene_id", "gene_name")) if (!col %in% names(vst_df)) input_error("the VST matrix has no '", col, "' column")
samples <- setdiff(names(vst_df), c("gene_id", "gene_name"))
if (length(samples) == 0) input_error("the VST matrix has no sample column")
if (anyDuplicated(names(vst_df))) input_error("the VST matrix has duplicated column names")
if (anyDuplicated(vst_df[["gene_id"]])) input_error("the VST matrix has duplicated gene_id values")
expr <- suppressWarnings(vapply(samples, function(s) as.numeric(vst_df[[s]]), numeric(nrow(vst_df))))
expr <- matrix(expr, nrow = nrow(vst_df), dimnames = list(vst_df[["gene_id"]], samples))
if (any(!is.finite(expr))) input_error("the VST matrix holds missing or non-numeric values")
gene_name_of <- setNames(vst_df[["gene_name"]], vst_df[["gene_id"]])

metadata <- read_tsv_chr(metadata_file, "sample metadata")
if (!"sample" %in% names(metadata)) input_error("the sample metadata has no 'sample' column")
if (anyDuplicated(metadata[["sample"]])) input_error("the sample metadata has duplicated sample IDs")
if (!setequal(metadata[["sample"]], samples)) {
    input_error("the sample metadata and the VST matrix name different samples (only in metadata: ",
                paste(setdiff(metadata[["sample"]], samples), collapse = ", "), "; only in the matrix: ",
                paste(setdiff(samples, metadata[["sample"]]), collapse = ", "), ")")
}
metadata <- metadata[match(samples, metadata[["sample"]]), , drop = FALSE]

trait_columns <- setdiff(names(metadata), "sample")
if (!is.na(traits_text)) {
    requested <- strsplit(traits_text, ",", fixed = TRUE)[[1]]
    unknown <- requested[!requested %in% trait_columns]
    if (length(requested) == 0 || endsWith(traits_text, ",") || length(unknown) > 0) {
        input_error("--traits must be a comma list of metadata columns other than 'sample' (",
                    paste(trait_columns, collapse = ", "), "); not columns: ", paste0("'", unknown, "'", collapse = ", "))
    }
    trait_columns <- unique(requested)
}

n_samples_input <- length(samples)
n_genes_input   <- nrow(vst_df)
guard <- max(min_samples, SAMPLE_FLOOR)

# ---------------------------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------------------------
bundle <- paste0(prefix, ".wgcna")
dir.create(bundle, showWarnings = FALSE)
table_path <- function(name) file.path(bundle, "tables", paste0(prefix, ".", name))
plot_base  <- function(name) file.path(bundle, "plots", paste0(prefix, ".", name))
write_tsv <- function(df, path) {
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    utils::write.table(df, path, sep = TAB, quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA", eol = NL)
}
artifacts <- list()
add_artifact <- function(kind, path, type, format, title, caption) {
    id <- paste0("wgcna.", kind)
    if (type == "plot") id <- paste0(id, ".", format)
    artifacts[[length(artifacts) + 1]] <<- list(
        id = id, type = type, format = format, path = substring(path, nchar(bundle) + 2L),
        section = "wgcna", kind = kind, contrast_id = NA_character_, title = title, caption = caption)
}
warnings_out <- character(0)

finish <- function(status, status_reason) {
    manifest <- list(
        schema_version = "1.0",
        module = "wgcna",
        analysis_id = analysis_id,
        status = status,
        status_reason = status_reason,
        params = list(
            min_samples = min_samples,
            top_var_genes = top_var_genes,
            traits = traits_text,
            network_type = NETWORK_TYPE,
            min_module_size = MIN_MODULE_SIZE,
            merge_cut_height = MERGE_CUT_HEIGHT,
            rsquared_cut = RSQUARED_CUT
        ),
        artifacts = artifacts,
        metrics = list(n_samples = n_samples_input, n_genes = n_genes_input),
        warnings = I(as.character(warnings_out))
    )
    json <- jsonlite::toJSON(manifest, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = TRUE)
    writeLines(json, file.path(bundle, "manifest.json"))
    writeLines(c(
        paste0('"', process_name, '":'),
        paste0("    r-base: ", paste(R.version[["major"]], R.version[["minor"]], sep = ".")),
        paste0("    r-wgcna: ", as.character(utils::packageVersion("WGCNA")))
    ), "versions.yml")
    log_out("status ", status, if (!is.na(status_reason)) paste0(" (", status_reason, ")") else "")
    quit(save = "no", status = 0)
}

# ---------------------------------------------------------------------------------------------
# 1. Sample guard, before any network code is loaded
# ---------------------------------------------------------------------------------------------
if (n_samples_input < guard) {
    log_out(n_samples_input, " samples, below the minimum of ", guard,
            " (--min_samples ", min_samples, "; WGCNA's own floor is ", SAMPLE_FLOOR, "): WGCNA skipped")
    finish("skipped", "too_few_samples")
}

suppressPackageStartupMessages(library(WGCNA))

# ---------------------------------------------------------------------------------------------
# 2. Gene and sample filters
# ---------------------------------------------------------------------------------------------
row_var <- apply(expr, 1, stats::var)
expr <- expr[row_var > 0, , drop = FALSE]
dat <- t(expr)                                   # samples in rows, genes in columns
gsg <- WGCNA::goodSamplesGenes(dat, verbose = 0)
if (!gsg[["allOK"]]) {
    removed <- rownames(dat)[!gsg[["goodSamples"]]]
    for (s in removed) {
        warnings_out <- c(warnings_out, paste0("sample_removed:", s))
        log_out("sample ", s, " rejected by goodSamplesGenes and kept out of the network")
    }
    if (sum(!gsg[["goodGenes"]]) > 0) log_out(sum(!gsg[["goodGenes"]]), " gene(s) rejected by goodSamplesGenes")
    dat <- dat[gsg[["goodSamples"]], gsg[["goodGenes"]], drop = FALSE]
    dat <- dat[, apply(dat, 2, stats::var) > 0, drop = FALSE]
}
samples_used <- rownames(dat)
if (length(samples_used) < guard) {
    log_out(length(samples_used), " samples left after goodSamplesGenes, below the minimum of ", guard, ": WGCNA skipped")
    finish("skipped", "too_few_samples")
}
gene_var <- apply(dat, 2, stats::var)
keep <- c_order(-gene_var, colnames(dat))[seq_len(min(top_var_genes, ncol(dat)))]
dat <- dat[, c_sort(colnames(dat)[keep]), drop = FALSE]
n_genes_used <- ncol(dat)
log_out(length(samples_used), " samples, ", n_genes_used, " genes used (of ", n_genes_input, ")")
if (n_genes_used < MIN_GENES) {
    log_out("fewer than ", MIN_GENES, " genes left after filtering: WGCNA skipped")
    finish("skipped", "too_few_genes")
}

# ---------------------------------------------------------------------------------------------
# 3. Soft threshold
# ---------------------------------------------------------------------------------------------
set.seed(1)
sft_output <- utils::capture.output(
    sft <- WGCNA::pickSoftThreshold(dat, networkType = NETWORK_TYPE, powerVector = POWER_VECTOR,
                                    RsquaredCut = RSQUARED_CUT, verbose = 0)
)
fit <- sft[["fitIndices"]]
if (!is.na(sft[["powerEstimate"]])) {
    power <- as.integer(sft[["powerEstimate"]])
    power_source <- "scale_free_fit"
    log_out("soft-threshold power ", power, ": the lowest power whose signed scale-free fit R^2 exceeds ", RSQUARED_CUT)
} else {
    power <- fallback_power(length(samples_used))
    power_source <- "fallback"
    warnings_out <- c(warnings_out, paste0("soft_threshold_fallback:", power))
    log_out("no soft-threshold power up to 20 reached scale-free R^2 ", RSQUARED_CUT, "; using the WGCNA FAQ fallback power ",
            power, " for a signed hybrid network with ", length(samples_used), " samples")
}
soft_table <- data.frame(power = fit[["Power"]], sft_r2 = sig6(fit[["SFT.R.sq"]]), slope = sig6(fit[["slope"]]),
                         truncated_r2 = sig6(fit[["truncated.R.sq"]]), mean_k = sig6(fit[["mean.k."]]),
                         median_k = sig6(fit[["median.k."]]), max_k = sig6(fit[["max.k."]]))
soft_path <- table_path("wgcna_soft_threshold.tsv")
write_tsv(soft_table, soft_path)

save_base_plot <- function(base, width, height, draw) {
    dir.create(dirname(base), showWarnings = FALSE, recursive = TRUE)
    ragg::agg_png(paste0(base, ".png"), width = width, height = height, units = "in", res = 150)
    draw()
    invisible(grDevices::dev.off())
    grDevices::pdf(paste0(base, ".pdf"), width = width, height = height, useDingbats = FALSE)
    draw()
    invisible(grDevices::dev.off())
}
soft_base <- plot_base("wgcna_soft_threshold")
save_base_plot(soft_base, 10, 4.8, function() {
    graphics::par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
    signed_r2 <- -sign(fit[["slope"]]) * fit[["SFT.R.sq"]]
    chosen <- fit[["Power"]] == power
    graphics::plot(fit[["Power"]], signed_r2, type = "n", xlab = "Soft-threshold power",
                   ylab = "Scale-free fit, signed R^2", ylim = range(c(signed_r2, RSQUARED_CUT, 0), na.rm = TRUE),
                   main = "Scale-free topology fit")
    graphics::abline(h = RSQUARED_CUT, col = "#B2182B", lty = 2)
    graphics::text(fit[["Power"]], signed_r2, labels = fit[["Power"]], col = ifelse(chosen, "#B2182B", "grey20"), cex = 0.9)
    if (any(chosen)) graphics::points(fit[["Power"]][chosen], signed_r2[chosen], cex = 2.6, col = "#B2182B", lwd = 1.5)
    graphics::mtext(paste0("chosen power ", power, if (power_source == "fallback") " (fallback)" else ""), side = 3, line = 0.2, cex = 0.8)
    graphics::plot(fit[["Power"]], fit[["mean.k."]], type = "n", xlab = "Soft-threshold power",
                   ylab = "Mean connectivity", main = "Mean connectivity")
    graphics::text(fit[["Power"]], fit[["mean.k."]], labels = fit[["Power"]], col = ifelse(chosen, "#B2182B", "grey20"), cex = 0.9)
    if (any(chosen)) graphics::points(fit[["Power"]][chosen], fit[["mean.k."]][chosen], cex = 2.6, col = "#B2182B", lwd = 1.5)
})
soft_caption <- paste0("Signed scale-free topology fit (", NETWORK_TYPE, " network) and mean connectivity per soft-threshold power; ",
                       "the dashed line is the R^2 cut ", RSQUARED_CUT, ". Chosen power ", power,
                       if (power_source == "fallback") " (WGCNA FAQ fallback: no power reached the cut)." else " (lowest power above the cut).")
add_artifact("soft_threshold_table", soft_path, "table", "tsv", "Soft-threshold fit",
             paste0("pickSoftThreshold fit indices per power (", NETWORK_TYPE, " network): scale-free fit R^2, slope, truncated R^2 and connectivity."))

# ---------------------------------------------------------------------------------------------
# 4. Modules
# ---------------------------------------------------------------------------------------------
cor <- WGCNA::cor
set.seed(1)
net <- WGCNA::blockwiseModules(
    dat, power = power, networkType = NETWORK_TYPE, TOMType = TOM_TYPE, corType = "pearson",
    minModuleSize = MIN_MODULE_SIZE, mergeCutHeight = MERGE_CUT_HEIGHT, deepSplit = DEEP_SPLIT,
    numericLabels = TRUE, saveTOMs = FALSE, randomSeed = 1, maxBlockSize = n_genes_used + 1L,
    nThreads = cpus, verbose = 0)
rm(cor)
labels <- as.integer(net[["colors"]])
names(labels) <- colnames(dat)
colours <- WGCNA::labels2colors(labels)
names(colours) <- colnames(dat)
module_labels <- c_sort(unique(labels[labels > 0]))
module_labels <- module_labels[order(module_labels)]
module_colours <- WGCNA::labels2colors(module_labels)
n_modules <- length(module_labels)
n_unassigned <- sum(labels == 0)
log_out(n_modules, " module(s), ", n_unassigned, " unassigned (grey) gene(s)")

summary_path <- table_path("wgcna_summary.tsv")
write_summary <- function() {
    write_tsv(data.frame(
        metric = c("n_samples", "n_genes_input", "n_genes_used", "power", "power_source", "n_modules", "n_unassigned_genes"),
        value = c(length(samples_used), n_genes_input, n_genes_used, power, power_source, n_modules, n_unassigned)),
        summary_path)
}
add_soft_plot <- function() {
    add_artifact("soft_threshold", paste0(soft_base, ".png"), "plot", "png", "Soft threshold", soft_caption)
    add_artifact("soft_threshold", paste0(soft_base, ".pdf"), "plot", "pdf", "Soft threshold", soft_caption)
}
summary_caption <- "Network construction summary: samples and genes used, soft-threshold power and its source, modules and unassigned genes."

if (n_modules == 0) {
    write_summary()
    add_artifact("wgcna_summary_table", summary_path, "table", "tsv", "WGCNA summary", summary_caption)
    add_soft_plot()
    finish("empty", "no_modules")
}

# ---------------------------------------------------------------------------------------------
# 5. Eigengenes and module membership
# ---------------------------------------------------------------------------------------------
me_names <- paste0("ME", module_colours)
eigengenes <- WGCNA::moduleEigengenes(dat, colors = colours, excludeGrey = TRUE)[["eigengenes"]]
eigengenes <- as.matrix(eigengenes[, me_names, drop = FALSE])
rownames(eigengenes) <- samples_used

kme <- rep(NA_real_, n_genes_used)
names(kme) <- colnames(dat)
for (i in seq_along(module_labels)) {
    genes <- colnames(dat)[labels == module_labels[i]]
    kme[genes] <- as.numeric(stats::cor(dat[, genes, drop = FALSE], eigengenes[, me_names[i]], use = "pairwise.complete.obs"))
}
kme_p <- ifelse(is.na(kme), NA_real_, WGCNA::corPvalueStudent(kme, length(samples_used)))

eigen_path <- table_path("wgcna_module_eigengenes.tsv")
eigen_df <- data.frame(sample = samples_used, check.names = FALSE)
eigen_df <- cbind(eigen_df, as.data.frame(sig6(eigengenes), check.names = FALSE))
write_tsv(eigen_df, eigen_path)

member_rank <- match(colours, c(module_colours, "grey"))
mem_order <- c_order(member_rank, -kme, colnames(dat))
membership <- data.frame(gene_id = colnames(dat), gene_name = unname(gene_name_of[colnames(dat)]), module = unname(colours),
                         kme = sig6(unname(kme)), kme_pvalue = sig6(unname(kme_p)))[mem_order, ]
member_path <- table_path("wgcna_module_membership.tsv")
write_tsv(membership, member_path)

# ---------------------------------------------------------------------------------------------
# 6. Traits: numeric columns as they are, categorical columns as 0/1 indicators
# ---------------------------------------------------------------------------------------------
meta_used <- metadata[match(samples_used, metadata[["sample"]]), , drop = FALSE]
trait_matrix <- list()
for (column in trait_columns) {
    raw <- meta_used[[column]]
    raw[raw %in% c("", "NA")] <- NA
    present <- raw[!is.na(raw)]
    numeric_values <- suppressWarnings(as.numeric(present))
    levels <- c_sort(unique(present))
    drop_reason <- NULL
    if (length(levels) < 2) {
        drop_reason <- "constant"
    } else if (length(present) > 0 && !any(is.na(numeric_values))) {
        trait_matrix[[column]] <- suppressWarnings(as.numeric(raw))
        next
    } else if (length(levels) == length(present)) {
        drop_reason <- "a distinct value per sample"
    } else if (length(levels) > MAX_TRAIT_LEVELS) {
        drop_reason <- paste0("more than ", MAX_TRAIT_LEVELS, " levels")
    }
    if (!is.null(drop_reason)) {
        warnings_out <- c(warnings_out, paste0("trait_dropped:", column))
        log_out("trait column '", column, "' dropped (", drop_reason, ")")
        next
    }
    use_levels <- if (length(levels) == 2) levels[2] else levels
    for (lv in use_levels) trait_matrix[[paste0(column, "_", lv)]] <- ifelse(is.na(raw), NA_real_, as.numeric(raw == lv))
}

trait_rows <- list()
if (length(trait_matrix) == 0) {
    warnings_out <- c(warnings_out, "no_usable_traits")
    log_out("no usable trait column: no module-trait table or heatmap")
} else {
    trait_names <- names(trait_matrix)
    cor_mat <- matrix(NA_real_, n_modules, length(trait_names), dimnames = list(me_names, trait_names))
    p_mat <- cor_mat
    for (me in me_names) for (tr in trait_names) {
        x <- eigengenes[, me]; y <- trait_matrix[[tr]]
        ok <- !is.na(x) & !is.na(y)
        r <- if (sum(ok) >= 3 && stats::sd(y[ok]) > 0) stats::cor(x[ok], y[ok]) else NA_real_
        p <- if (is.na(r)) NA_real_ else WGCNA::corPvalueStudent(r, sum(ok))
        cor_mat[me, tr] <- r; p_mat[me, tr] <- p
        trait_rows[[length(trait_rows) + 1]] <- data.frame(module = me, trait = tr, cor = sig6(r), pvalue = sig6(p), n_obs = sum(ok))
    }
    trait_path <- table_path("wgcna_module_trait.tsv")
    write_tsv(do.call(rbind, trait_rows), trait_path)

    suppressPackageStartupMessages(library(ComplexHeatmap))
    cell_text <- matrix(ifelse(is.na(cor_mat), "NA", paste0(formatC(cor_mat, format = "f", digits = 2), NL, "(p ", formatC(p_mat, format = "g", digits = 2), ")")),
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
    trait_base <- plot_base("wgcna_module_trait")
    width <- 3.5 + 1.1 * length(trait_names)
    height <- 2.5 + 0.45 * n_modules
    save_base_plot(trait_base, width, height, function() ComplexHeatmap::draw(ht, padding = grid::unit(c(2, 4, 2, 4), "mm")))
}

# ---------------------------------------------------------------------------------------------
# 7. Summary and manifest
# ---------------------------------------------------------------------------------------------
write_summary()
add_artifact("module_eigengene_table", eigen_path, "table", "tsv", "Module eigengenes",
             "Module eigengene (first principal component of the module's genes) per sample, one column per module; grey (unassigned) excluded.")
add_artifact("module_membership_table", member_path, "table", "tsv", "Module membership",
             "Module of every gene used and its kME (correlation with its module eigengene) with Student p-value; grey means unassigned (kME NA).")
if (length(trait_rows) > 0) {
    add_artifact("module_trait_table", trait_path, "table", "tsv", "Module-trait correlation",
                 "Pearson correlation of each module eigengene with each trait (numeric columns as they are, categorical columns as 0/1 indicators), pairwise complete observations, Student p-value.")
}
add_artifact("wgcna_summary_table", summary_path, "table", "tsv", "WGCNA summary", summary_caption)
add_soft_plot()
if (length(trait_rows) > 0) {
    trait_caption <- "Correlation of each module eigengene with each trait; cells show the correlation and its p-value, colours run from -1 (blue) to 1 (red)."
    add_artifact("module_trait_heatmap", paste0(trait_base, ".png"), "plot", "png", "Module-trait heatmap", trait_caption)
    add_artifact("module_trait_heatmap", paste0(trait_base, ".pdf"), "plot", "pdf", "Module-trait heatmap", trait_caption)
}
finish("ok", NA_character_)
