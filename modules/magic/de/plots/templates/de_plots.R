#!/usr/bin/env Rscript

# DE_PLOTS (magic): the tables written by DESEQ2 to one bundle directory <prefix>.de_plots/ with
# EDA, per-contrast and multi-contrast figures and a manifest.json (PLAN.md 6.7, 7.3, 14.6 item 7,
# 14.7, 14.8 item 8, 14.10 item 2, 14.11 item 1, 14.17 items 4, 6 and 7; task 04 brief sections 4
# and 5; task 12c brief sections 1.1, 1.2 and 1.4).
#
# Layout: whole-analysis files (PCA, sample distances, Venn, UpSet, requested-genes table) at the
# top of the bundle; every file of one contrast in the folder <contrast_id>/. File names keep the
# <prefix>. form. DEG rule (all modules): padj < alpha, log2FoldChange not NA and not 0, and
# |log2FoldChange| >= lfc_threshold; up = DEG with log2FoldChange > 0, down = DEG with < 0.
#
# Nextflow renders this file as a template before R runs it: this script therefore uses no
# dollar sign and no backslash of its own. Tab, newline and the regex end anchor come from
# intToUtf8().

invisible(Sys.setlocale("LC_COLLATE", "C"))
set.seed(1)
options(warn = 1, stringsAsFactors = FALSE)
# any device opened implicitly (text metrics) goes nowhere, so no Rplots.pdf is written
options(device = function(...) grDevices::pdf(file = NULL))

suppressPackageStartupMessages({
    library(jsonlite)
    library(ggplot2)
    library(ggrepel)
    library(ComplexHeatmap)
    library(circlize)
    library(ggVennDiagram)
    library(UpSetR)
    library(ragg)
    library(RColorBrewer)
})
ComplexHeatmap::ht_opt(message = FALSE)

TAB    <- intToUtf8(9L)
NL     <- intToUtf8(10L)
DOLLAR <- intToUtf8(36L)

# ---------------------------------------------------------------------------------------------
# Values from Nextflow
# ---------------------------------------------------------------------------------------------
nf_text <- function(x) if (is.null(x) || length(x) == 0 || x %in% c("", "null", "[]")) "" else x

prefix <- nf_text("${task.ext.prefix}")
if (prefix == "") prefix <- "${meta.id}"
analysis_id        <- "${meta.id}"
process_name       <- "${task.process}"
vst_file           <- nf_text("${vst}")
vst_bc_file        <- nf_text("${vst_batch_corrected}")
norm_file          <- nf_text("${normalized_counts}")
metadata_file      <- nf_text("${sample_metadata}")
contrasts_file     <- nf_text("${contrasts}")
results_text       <- nf_text("${results}")
genes_file         <- nf_text("${genes_of_interest}")
counts_file        <- nf_text("${counts}")
args_text          <- nf_text(r"---(${task.ext.args})---")

# ---------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------
input_error <- function(...) {
    cat("DE_PLOTS input error: ", ..., NL, sep = "", file = stderr())
    quit(save = "no", status = 1)
}
log_err  <- function(...) cat("[de_plots] ", ..., NL, sep = "", file = stderr())
announce <- function(code, message) cat("DE_PLOTS WARNING: ", code, " - ", message, NL, sep = "", file = stderr())

full_match <- function(pattern, x) grepl(paste0("^(?:", pattern, ")", DOLLAR), x, perl = TRUE)
ID_PATTERN     <- "[A-Za-z0-9_.-]{1,64}"
COLUMN_PATTERN <- "[A-Za-z][A-Za-z0-9_]*"
GENE_TOKEN     <- "[A-Za-z0-9_.:-]{1,64}"
c_sort  <- function(x) sort(x, method = "radix")
quote_list <- function(x) paste(x, collapse = ", ")
fmt_num <- function(x) format(x, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)

# ---------------------------------------------------------------------------------------------
# Options (ext.args): --key value pairs only
# ---------------------------------------------------------------------------------------------
KNOWN_OPTIONS <- c("alpha", "lfc_threshold", "top_n", "genes", "color_by")
opt <- list()
tokens <- if (args_text == "") character(0) else strsplit(trimws(args_text), "[[:space:]]+")[[1]]
i <- 1L
while (i <= length(tokens)) {
    token <- tokens[i]
    if (!startsWith(token, "--")) input_error("unexpected value '", token, "' in ext.args (options are --key value pairs)")
    key <- substring(token, 3L)
    value <- NA_character_
    if (grepl("=", key, fixed = TRUE)) {
        value <- sub("^[^=]*=", "", key)
        key <- sub("=.*", "", key)
    }
    if (!key %in% KNOWN_OPTIONS) {
        input_error("unknown option '--", key, "' in ext.args (known options: ", paste0("--", KNOWN_OPTIONS, collapse = ", "), ")")
    }
    if (is.na(value)) {
        if (i == length(tokens) || startsWith(tokens[i + 1L], "--")) input_error("option '--", key, "' needs a value")
        value <- tokens[i + 1L]
        i <- i + 1L
    }
    if (!is.null(opt[[key]])) input_error("option '--", key, "' is given twice")
    opt[[key]] <- value
    i <- i + 1L
}

NUMBER_PATTERN  <- "[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?"
INTEGER_PATTERN <- "[0-9]+"
alpha_text <- if (is.null(opt[["alpha"]])) "0.05" else opt[["alpha"]]
alpha <- if (full_match(NUMBER_PATTERN, alpha_text)) as.numeric(alpha_text) else NA_real_
if (is.na(alpha) || !(alpha > 0 && alpha < 1)) input_error("--alpha must be a number between 0 and 1 (exclusive); got '", alpha_text, "'")
lfc_text <- if (is.null(opt[["lfc_threshold"]])) "0" else opt[["lfc_threshold"]]
lfc_threshold <- if (full_match(NUMBER_PATTERN, lfc_text)) as.numeric(lfc_text) else NA_real_
if (is.na(lfc_threshold) || !is.finite(lfc_threshold) || lfc_threshold < 0) input_error("--lfc_threshold must be a number >= 0; got '", lfc_text, "'")
top_text <- if (is.null(opt[["top_n"]])) "20" else opt[["top_n"]]
if (!full_match(INTEGER_PATTERN, top_text) || as.numeric(top_text) < 1 || as.numeric(top_text) > 100000) {
    input_error("--top_n must be an integer >= 1; got '", top_text, "'")
}
top_n <- as.integer(top_text)
# the DEG rule as captions state it: no fold-change cut-off is named when the threshold is 0
deg_rule_text <- if (lfc_threshold > 0) paste0("padj < ", fmt_num(alpha), " and |log2FC| >= ", fmt_num(lfc_threshold)) else
    paste0("padj < ", fmt_num(alpha))
genes_option    <- opt[["genes"]]      # NULL when absent
color_by_option <- opt[["color_by"]]   # NULL when absent

# ---------------------------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------------------------
read_tsv_text <- function(path, what) {
    if (path == "") input_error("no ", what, " file was given")
    df <- tryCatch(
        utils::read.delim(path, header = TRUE, sep = TAB, quote = "", comment.char = "",
                          colClasses = "character", na.strings = character(0), check.names = FALSE),
        error = function(e) input_error("cannot read the ", what, " file '", basename(path), "': ", conditionMessage(e))
    )
    if (anyDuplicated(names(df))) input_error("the ", what, " file '", basename(path), "' has duplicated column names")
    df
}

# --- sample metadata
metadata <- read_tsv_text(metadata_file, "sample_metadata")
if (!"sample" %in% names(metadata)) input_error("the sample_metadata file '", basename(metadata_file), "' has no 'sample' column")
samples <- metadata[["sample"]]
bad_samples <- samples[!full_match(ID_PATTERN, samples)]
if (length(bad_samples) > 0) input_error("sample IDs in '", basename(metadata_file), "' must match ", ID_PATTERN, ": ", quote_list(bad_samples))
if (anyDuplicated(samples)) input_error("duplicated sample IDs in '", basename(metadata_file), "'")
n_samples <- length(samples)

# --- matrices (PLAN.md 6.1)
read_matrix <- function(path, what) {
    df <- read_tsv_text(path, what)
    for (col in c("gene_id", "gene_name")) if (!col %in% names(df)) input_error("the ", what, " file '", basename(path), "' has no '", col, "' column")
    columns <- setdiff(names(df), c("gene_id", "gene_name"))
    if (!setequal(columns, samples) || length(columns) != length(samples)) {
        input_error("the sample columns of the ", what, " file '", basename(path), "' (", quote_list(columns),
                    ") differ from the samples of '", basename(metadata_file), "' (", quote_list(samples), ")")
    }
    if (anyDuplicated(df[["gene_id"]])) input_error("duplicated gene_id in the ", what, " file '", basename(path), "'")
    values <- suppressWarnings(vapply(samples, function(s) as.numeric(df[[s]]), numeric(nrow(df))))
    values <- matrix(values, nrow = nrow(df), ncol = length(samples), dimnames = list(df[["gene_id"]], samples))
    if (any(!is.finite(values))) input_error("the ", what, " file '", basename(path), "' holds a value that is not a finite number")
    names_out <- df[["gene_name"]]
    names_out[names_out == "" | names_out == "NA"] <- df[["gene_id"]][names_out == "" | names_out == "NA"]
    list(values = values, gene_name = stats::setNames(names_out, df[["gene_id"]]))
}
vst  <- read_matrix(vst_file, "vst")
norm <- read_matrix(norm_file, "normalized_counts")
vst_bc <- if (vst_bc_file == "") NULL else read_matrix(vst_bc_file, "vst_batch_corrected")
gene_name_of <- vst[["gene_name"]]
n_genes <- nrow(vst[["values"]])

# --- colour variables
if (!is.null(color_by_option)) {
    color_by <- trimws(strsplit(color_by_option, ",", fixed = TRUE)[[1]])
    color_by <- unique(color_by[color_by != ""])
    unknown <- setdiff(color_by, names(metadata))
    if (length(unknown) > 0) input_error("--color_by column(s) not in '", basename(metadata_file), "': ", quote_list(unknown))
}

# --- resolved contrasts table
contrasts <- read_tsv_text(contrasts_file, "contrasts")
for (col in c("contrast_id", "variable", "reference", "target", "comparison", "resolved_as")) {
    if (!col %in% names(contrasts)) input_error("the contrasts table '", basename(contrasts_file), "' has no '", col, "' column")
}
if (anyDuplicated(contrasts[["contrast_id"]])) input_error("duplicated contrast_id in '", basename(contrasts_file), "'")
if (is.null(color_by_option)) {
    color_by <- unique(contrasts[["variable"]])
    color_by <- color_by[color_by %in% names(metadata) & color_by != "sample"]
}
color_by_param <- if (!is.null(color_by_option)) color_by_option else if (length(color_by) > 0) paste(color_by, collapse = ",") else NULL

# --- results files and their contrast IDs (PLAN.md 14.6 item 7)
SUFFIX <- ".deseq2.results.tsv"
results_files <- if (results_text == "") character(0) else strsplit(trimws(results_text), "[[:space:]]+")[[1]]
results_ids <- vapply(results_files, function(f) {
    name <- basename(f)
    if (!endsWith(name, SUFFIX)) input_error("results file '", name, "' does not end in ", SUFFIX)
    id <- substring(name, 1L, nchar(name) - nchar(SUFFIX))
    if (startsWith(id, paste0(prefix, "."))) id <- substring(id, nchar(prefix) + 2L)
    id
}, character(1), USE.NAMES = FALSE)
bad_ids <- results_ids[!full_match(ID_PATTERN, results_ids)]
if (length(bad_ids) > 0) input_error("contrast ID(s) derived from results file names do not match ", ID_PATTERN, ": '", paste(bad_ids, collapse = "', '"), "'")
if (anyDuplicated(results_ids)) input_error("contrast ID(s) given by more than one results file: ", quote_list(unique(results_ids[duplicated(results_ids)])))
not_listed <- setdiff(results_ids, contrasts[["contrast_id"]])
if (length(not_listed) > 0) {
    input_error("results file(s) for contrast ID(s) not in the contrasts table '", basename(contrasts_file), "': ",
                quote_list(not_listed), " (files: ", quote_list(basename(results_files[results_ids %in% not_listed])), ")")
}
tested <- contrasts[["resolved_as"]] != "skipped"
# A tested contrast gets the folder <contrast_id>/ beside the whole-analysis files. An ID that is
# '.' or '..', or that names a top-level file of this bundle (compared without case, for
# case-insensitive file systems), cannot be such a folder and is rejected before anything is written.
TOP_LEVEL_NAMES <- c("manifest.json", paste0(prefix, ".requested_genes.tsv"),
                     paste0(prefix, ".", rep(c("pca", "pca_batch_corrected", "sample_distance", "venn", "upset"), each = 2), ".", c("png", "pdf")),
                     paste0(prefix, ".", rep(c("pca", "pca_batch_corrected"), each = 2), ".", c("scores", "variance"), ".tsv"))
unsafe_ids <- results_ids[results_ids %in% c(".", "..") | tolower(results_ids) %in% tolower(TOP_LEVEL_NAMES)]
if (length(unsafe_ids) > 0) {
    input_error("contrast ID(s) that cannot be a folder of the bundle ('.', '..' or the name of a top-level file of ",
                prefix, ".de_plots/): '", paste(unsafe_ids, collapse = "', '"), "'")
}
for_skipped <- intersect(results_ids, contrasts[["contrast_id"]][!tested])
if (length(for_skipped) > 0) input_error("results file(s) given for contrast(s) that the contrasts table marks as skipped: ", quote_list(for_skipped))

# --- requested genes
requested_raw <- character(0)
if (genes_file != "") {
    lines <- trimws(readLines(genes_file, warn = FALSE))
    requested_raw <- c(requested_raw, lines[lines != "" & !startsWith(lines, "#")])
}
if (!is.null(genes_option)) {
    parts <- trimws(strsplit(genes_option, ",", fixed = TRUE)[[1]])
    requested_raw <- c(requested_raw, parts[parts != ""])
}
requested_raw <- unique(requested_raw)
requested <- requested_raw[full_match(GENE_TOKEN, requested_raw)]
n_invalid <- length(requested_raw) - length(requested)

# ---------------------------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------------------------
bundle <- paste0(prefix, ".de_plots")
dir.create(bundle, showWarnings = FALSE)
relative <- function(path) substring(path, nchar(bundle) + 2L)
# whole-analysis figures at the top of the bundle; a contrast's figures in its own folder
plot_stem <- function(name, contrast_id = NA_character_) {
    dir <- if (is.na(contrast_id)) bundle else file.path(bundle, contrast_id)
    dir.create(dir, showWarnings = FALSE)
    file.path(dir, paste0(prefix, ".", name))
}

artifacts <- list()
add_artifact <- function(id, type, format, path, section, kind, title, caption, contrast_id = NA_character_) {
    artifacts[[length(artifacts) + 1L]] <<- list(
        id = id, type = type, format = format, path = relative(path), section = section,
        kind = kind, contrast_id = contrast_id, title = title, caption = caption)
}
# one figure = one PNG (ragg, 150 dpi) and one single-page PDF (base pdf device)
n_plots <- 0L
save_figure <- function(draw, name, id_stem, section, kind, title, caption, width, height, contrast_id = NA_character_) {
    stem <- plot_stem(name, contrast_id)
    ragg::agg_png(paste0(stem, ".png"), width = width, height = height, units = "in", res = 150)
    draw()
    grDevices::dev.off()
    grDevices::pdf(paste0(stem, ".pdf"), width = width, height = height, onefile = FALSE, useDingbats = FALSE)
    draw()
    grDevices::dev.off()
    add_artifact(paste0(id_stem, ".png"), "plot", "png", paste0(stem, ".png"), section, kind, title, caption, contrast_id)
    add_artifact(paste0(id_stem, ".pdf"), "plot", "pdf", paste0(stem, ".pdf"), section, kind, title, caption, contrast_id)
    n_plots <<- n_plots + 1L
}
print_quiet <- function(p) suppressWarnings(suppressMessages(print(p)))

warn_requested <- character(0)
warn_samples   <- character(0)
warn_nodegs    <- character(0)
warn_sets      <- character(0)

write_tsv <- function(df, path) {
    utils::write.table(df, path, sep = TAB, quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA", eol = NL)
}

write_versions <- function() {
    writeLines(c(
        paste0('"', process_name, '":'),
        paste0("    r-base: ", paste(R.version[["major"]], R.version[["minor"]], sep = ".")),
        paste0("    r-ggplot2: ", as.character(utils::packageVersion("ggplot2"))),
        paste0("    r-ggrepel: ", as.character(utils::packageVersion("ggrepel"))),
        paste0("    bioconductor-complexheatmap: ", as.character(utils::packageVersion("ComplexHeatmap"))),
        paste0("    r-circlize: ", as.character(utils::packageVersion("circlize"))),
        paste0("    r-ggvenndiagram: ", as.character(utils::packageVersion("ggVennDiagram"))),
        paste0("    r-upsetr: ", as.character(utils::packageVersion("UpSetR"))),
        paste0("    r-ragg: ", as.character(utils::packageVersion("ragg"))),
        paste0("    r-rcolorbrewer: ", as.character(utils::packageVersion("RColorBrewer")))
    ), "versions.yml")
}

write_manifest <- function() {
    status <- if (n_plots > 0) "ok" else "empty"
    manifest <- list(
        schema_version = "1.0",
        module = "de_plots",
        analysis_id = analysis_id,
        status = status,
        status_reason = if (status == "ok") NA_character_ else "no_plots",
        params = list(
            alpha = alpha,
            lfc_threshold = lfc_threshold,
            top_n = top_n,
            color_by = color_by_param,
            n_requested_genes = length(requested)
        ),
        artifacts = artifacts,
        metrics = list(n_samples = n_samples, n_genes = n_genes),
        warnings = I(as.character(c(warn_requested, warn_samples, warn_nodegs, warn_sets)))
    )
    json <- jsonlite::toJSON(manifest, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = TRUE)
    writeLines(json, file.path(bundle, "manifest.json"))
    log_err("status ", status, ": ", n_plots, " figure(s), ", length(artifacts), " artifact(s)")
}

# ---------------------------------------------------------------------------------------------
# Requested genes: match on gene_id, gene_id without its version suffix, or gene_name
# (PLAN.md 14.8 item 8); a token matching several genes keeps them all, in gene_id order
# ---------------------------------------------------------------------------------------------
vst_ids <- rownames(vst[["values"]])
unversioned <- sub(paste0("[.][0-9]+", DOLLAR), "", vst_ids)
requested_rows <- list()
requested_found <- character(0)
for (token in requested) {
    hits <- c_sort(vst_ids[vst_ids == token | unversioned == token | unname(gene_name_of[vst_ids]) == token])
    if (length(hits) == 0) {
        requested_rows[[length(requested_rows) + 1L]] <- data.frame(requested = token, gene_id = NA_character_, gene_name = NA_character_, status = "not_found")
    } else {
        requested_rows[[length(requested_rows) + 1L]] <- data.frame(requested = token, gene_id = hits, gene_name = unname(gene_name_of[hits]), status = "found")
        requested_found <- c(requested_found, hits)
    }
}
requested_found <- unique(requested_found)

# Expression status of each requested token (additive columns of the requested-genes table; the
# columns requested, gene_id, gene_name and status keep their meaning): expressed = matched in the
# VST matrix, which holds exactly the genes that passed the DESEQ2 expression filter;
# low_expression = not in the VST matrix but in the count matrix given to DESEQ2 (so below that
# filter); not_in_annotation = in neither; not_assessed = not in the VST matrix and no count matrix
# was given. max_count: the largest rounded count of the matched gene(s) over the samples of the
# analysis (NA when the token matches no gene of the count matrix or no count matrix was given).
counts_info <- NULL
if (counts_file != "" && length(requested) > 0) {
    cdf <- read_tsv_text(counts_file, "counts")
    if (!"gene_id" %in% names(cdf)) input_error("the counts file '", basename(counts_file), "' has no 'gene_id' column")
    count_samples <- intersect(samples, names(cdf))
    if (length(count_samples) == 0) input_error("the counts file '", basename(counts_file), "' has none of the samples of '", basename(metadata_file), "'")
    cvalues <- suppressWarnings(vapply(count_samples, function(s) as.numeric(cdf[[s]]), numeric(nrow(cdf))))
    cvalues <- matrix(cvalues, nrow = nrow(cdf), ncol = length(count_samples))
    counts_info <- list(
        id = cdf[["gene_id"]],
        unversioned = sub(paste0("[.][0-9]+", DOLLAR), "", cdf[["gene_id"]]),
        name = if ("gene_name" %in% names(cdf)) cdf[["gene_name"]] else rep(NA_character_, nrow(cdf)),
        max = apply(round(cvalues), 1, function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)))
}
count_hits <- function(token) {
    if (is.null(counts_info)) return(integer(0))
    which(counts_info[["id"]] == token | counts_info[["unversioned"]] == token | (!is.na(counts_info[["name"]]) & counts_info[["name"]] == token))
}
for (k in seq_along(requested_rows)) {
    r <- requested_rows[[k]]
    hits <- count_hits(r[["requested"]][1])
    if (r[["status"]][1] == "found") {
        r[["expression_status"]] <- "expressed"
        r[["max_count"]] <- if (is.null(counts_info)) NA_real_ else counts_info[["max"]][match(r[["gene_id"]], counts_info[["id"]])]
    } else {
        r[["expression_status"]] <- if (is.null(counts_info)) "not_assessed" else if (length(hits) > 0) "low_expression" else "not_in_annotation"
        r[["max_count"]] <- if (length(hits) > 0) max(counts_info[["max"]][hits], na.rm = TRUE) else NA_real_
    }
    requested_rows[[k]] <- r
}
n_not_found <- sum(vapply(requested_rows, function(r) r[["status"]][1] == "not_found", logical(1)))
if (n_invalid > 0) {
    warn_requested <- c(warn_requested, paste0("requested_genes_invalid:", n_invalid))
    announce("requested_genes_invalid", paste0(n_invalid, " requested gene token(s) do not match ", GENE_TOKEN, " and were dropped"))
}
if (n_not_found > 0) {
    warn_requested <- c(warn_requested, paste0("requested_genes_not_found:", n_not_found))
    announce("requested_genes_not_found", paste0(n_not_found, " requested gene(s) are not in the VST matrix: ",
                                                 quote_list(vapply(Filter(function(r) r[["status"]][1] == "not_found", requested_rows), function(r) r[["requested"]][1], character(1)))))
}

# ---------------------------------------------------------------------------------------------
# Empty: a VST matrix without gene rows (DESEQ2 no_genes_pass_filter); nothing can be drawn
# ---------------------------------------------------------------------------------------------
write_requested_table <- function() {
    if (length(requested) == 0) return(invisible(NULL))
    path <- file.path(bundle, paste0(prefix, ".requested_genes.tsv"))
    write_tsv(do.call(rbind, requested_rows), path)
    add_artifact("de_plots.requested_genes", "table", "tsv", path, "eda", "requested_genes", "Requested genes",
                 paste0(length(requested), " requested gene(s): ", length(requested) - n_not_found, " found in the VST matrix, ",
                        n_not_found, " not found. Matched on gene_id, gene_id without version suffix, or gene_name.",
                        " expression_status: expressed (in the VST matrix, that is it passed the DESeq2 expression filter),",
                        " low_expression (in the count matrix but below that filter), not_in_annotation (not in the count matrix),",
                        " not_assessed (not in the VST matrix and no count matrix given); max_count: largest rounded count over the samples."))
}

if (n_genes == 0) {
    log_err("the VST matrix has no gene rows; nothing to draw")
    write_requested_table()
    write_manifest()
    write_versions()
    quit(save = "no", status = 0)
}

# every tested contrast needs exactly one results file
missing <- setdiff(contrasts[["contrast_id"]][tested], results_ids)
if (length(missing) > 0) {
    input_error("no results file for tested contrast(s) ", quote_list(missing), " of '", basename(contrasts_file),
                "' (expected ", paste0(prefix, ".", missing, SUFFIX, collapse = ", "), ")")
}

# ---------------------------------------------------------------------------------------------
# Colours, shared by all figures
# ---------------------------------------------------------------------------------------------
PALETTES <- c("Dark2", "Set2", "Paired", "Set1", "Accent", "Set3")
level_colours <- function(variable) {
    levels <- c_sort(unique(metadata[[variable]]))
    index <- match(variable, color_by)
    palette <- PALETTES[((if (is.na(index)) 1L else index) - 1L) %% length(PALETTES) + 1L]
    base <- RColorBrewer::brewer.pal(RColorBrewer::brewer.pal.info[palette, "maxcolors"], palette)
    colours <- if (length(levels) <= length(base)) base[seq_along(levels)] else grDevices::colorRampPalette(base)(length(levels))
    stats::setNames(colours, levels)
}
SHAPES <- c(16, 17, 15, 18, 8, 3, 4, 0, 1, 2, 5, 6)
column_annotation <- function(columns) {
    if (length(color_by) == 0) return(NULL)
    frame <- metadata[match(columns, samples), color_by, drop = FALSE]
    colours <- lapply(color_by, function(v) level_colours(v)[c_sort(unique(frame[[v]]))])
    names(colours) <- color_by
    ComplexHeatmap::HeatmapAnnotation(df = frame, col = colours, annotation_name_side = "right",
                                      annotation_name_gp = grid::gpar(fontsize = 10))
}
colour_text <- function() {
    if (length(color_by) == 0) return("")
    paste0(", coloured by ", color_by[1], if (length(color_by) > 1) paste0(" and shaped by ", color_by[2]) else "")
}

# ---------------------------------------------------------------------------------------------
# EDA: PCA, batch-corrected PCA, sample distances
# ---------------------------------------------------------------------------------------------
# The PCA is computed once per matrix; the figure and the coordinate tables are written from
# the same result, so the interactive PCA of the report shows exactly the static figure's points.
compute_pca <- function(mat) {
    variances <- apply(mat, 1, stats::var)
    top <- order(-variances, rownames(mat), method = "radix")[seq_len(min(500L, nrow(mat)))]
    pca <- stats::prcomp(t(mat[top, , drop = FALSE]), center = TRUE, scale. = FALSE)
    total <- sum(pca[["sdev"]]^2)
    percent <- if (total > 0) pca[["sdev"]]^2 / total * 100 else rep(0, length(pca[["sdev"]]))
    list(scores = pca[["x"]], percent = percent, n_genes = length(top))
}

PCA_MAX_COMPONENTS <- 10L
write_pca_tables <- function(result, name, id_stem, title, matrix_text) {
    k <- min(PCA_MAX_COMPONENTS, ncol(result[["scores"]]))
    scores <- data.frame(sample = rownames(result[["scores"]]), result[["scores"]][, seq_len(k), drop = FALSE], check.names = FALSE)
    names(scores) <- c("sample", paste0("PC", seq_len(k)))
    path <- file.path(bundle, paste0(prefix, ".", name, ".scores.tsv"))
    write_tsv(scores, path)
    add_artifact(paste0(id_stem, "_scores"), "table", "tsv", path, "eda", paste0(name, "_scores"), paste0(title, ": sample coordinates"),
                 paste0("Coordinates of every sample on the first ", k, " principal components of ", matrix_text, " (the ", result[["n_genes"]],
                        " most variable genes, centred, not scaled); the same computation as the PCA figure."))
    variance <- data.frame(component = paste0("PC", seq_along(result[["percent"]])), variance_percent = result[["percent"]])
    path <- file.path(bundle, paste0(prefix, ".", name, ".variance.tsv"))
    write_tsv(variance, path)
    add_artifact(paste0(id_stem, "_variance"), "table", "tsv", path, "eda", paste0(name, "_variance"), paste0(title, ": variance explained"),
                 paste0("Percentage of the total variance of the ", result[["n_genes"]], " genes used that each principal component of ", matrix_text, " explains."))
}

draw_pca <- function(result, label) {
    percent <- result[["percent"]]
    scores <- result[["scores"]]
    pc2 <- if (ncol(scores) >= 2) scores[, 2] else rep(0, nrow(scores))
    df <- data.frame(sample = rownames(scores), PC1 = scores[, 1], PC2 = pc2)
    if (length(color_by) >= 1) {
        df[["colour"]] <- factor(metadata[[color_by[1]]][match(df[["sample"]], samples)], levels = c_sort(unique(metadata[[color_by[1]]])))
    }
    if (length(color_by) >= 2) {
        shape_levels <- c_sort(unique(metadata[[color_by[2]]]))
        df[["shape"]] <- factor(metadata[[color_by[2]]][match(df[["sample"]], samples)], levels = shape_levels)
    }
    p <- ggplot(df, aes(x = .data[["PC1"]], y = .data[["PC2"]]))
    point_aes <- if (length(color_by) >= 2) aes(colour = .data[["colour"]], shape = .data[["shape"]]) else
        if (length(color_by) == 1) aes(colour = .data[["colour"]]) else aes()
    p <- p + geom_point(point_aes, size = 3.5)
    if (length(color_by) >= 1) p <- p + scale_colour_manual(values = level_colours(color_by[1]), name = color_by[1], drop = TRUE)
    if (length(color_by) >= 2) p <- p + scale_shape_manual(values = rep(SHAPES, length.out = length(shape_levels)), name = color_by[2], drop = TRUE)
    if (nrow(df) <= 30) {
        p <- p + ggrepel::geom_text_repel(aes(label = .data[["sample"]]), size = 3.2, seed = 1, max.overlaps = Inf,
                                          box.padding = 0.4, min.segment.length = 0)
    }
    p + labs(title = label, x = sprintf("PC1 (%.1f%% of variance)", percent[1]),
             y = sprintf("PC2 (%.1f%% of variance)", if (length(percent) >= 2) percent[2] else 0)) +
        theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"))
}

draw_distance <- function() {
    d <- stats::dist(t(vst[["values"]]))
    dm <- as.matrix(d)
    top_value <- if (max(dm) > 0) max(dm) else 1
    clustering <- stats::hclust(d)
    ht <- ComplexHeatmap::Heatmap(
        dm, name = "distance",
        col = circlize::colorRamp2(c(0, top_value), c("#08306B", "#F7FBFF")),
        cluster_rows = clustering, cluster_columns = clustering,
        top_annotation = column_annotation(colnames(dm)),
        column_title = "Sample distances (Euclidean, VST)",
        row_names_gp = grid::gpar(fontsize = 9), column_names_gp = grid::gpar(fontsize = 9),
        use_raster = FALSE)
    ComplexHeatmap::draw(ht, merge_legend = TRUE)
}

if (n_samples >= 3) {
    caption_pca <- paste0("First two principal components of the VST matrix (the ", min(500L, n_genes),
                          " most variable genes, centred, not scaled)", colour_text(), ".")
    pca_vst <- compute_pca(vst[["values"]])
    save_figure(function() print_quiet(draw_pca(pca_vst, "PCA (VST)")), "pca", "de_plots.pca", "eda", "pca", "PCA",
                caption_pca, 7, 6)
    pca_bc <- NULL
    if (!is.null(vst_bc)) {
        pca_bc <- compute_pca(vst_bc[["values"]])
        save_figure(function() print_quiet(draw_pca(pca_bc, "PCA (batch-corrected VST)")), "pca_batch_corrected",
                    "de_plots.pca_batch_corrected", "eda", "pca_batch_corrected", "PCA, batch-corrected",
                    paste(sub("of the VST matrix", "of the batch-corrected VST matrix", caption_pca, fixed = TRUE),
                          "The batch-corrected matrix is for exploration only."), 7, 6)
    }
    side <- max(6, 2.5 + 0.3 * n_samples)
    save_figure(draw_distance, "sample_distance", "de_plots.sample_distance", "eda", "sample_distance", "Sample distances",
                paste0("Euclidean distances between samples on the VST matrix (all ", n_genes, " genes), rows and columns clustered",
                       if (length(color_by) > 0) paste0(", annotated by ", quote_list(color_by)) else "", "."),
                side + 1, side)
    write_pca_tables(pca_vst, "pca", "de_plots.pca", "PCA", "the VST matrix")
    if (!is.null(pca_bc)) write_pca_tables(pca_bc, "pca_batch_corrected", "de_plots.pca_batch_corrected", "PCA, batch-corrected", "the batch-corrected VST matrix")
} else {
    warn_samples <- "too_few_samples_for_eda"
    announce("too_few_samples_for_eda", paste0(n_samples, " sample(s); PCA and sample distances need at least 3"))
}
write_requested_table()

# ---------------------------------------------------------------------------------------------
# Per contrast
# ---------------------------------------------------------------------------------------------
read_results <- function(path) {
    df <- read_tsv_text(path, "results")
    for (col in c("gene_id", "gene_name", "log2FoldChange", "padj")) {
        if (!col %in% names(df)) input_error("the results file '", basename(path), "' has no '", col, "' column")
    }
    df[["lfc"]] <- suppressWarnings(as.numeric(df[["log2FoldChange"]]))
    df[["padj_num"]] <- suppressWarnings(as.numeric(df[["padj"]]))
    df[["gene_name"]][df[["gene_name"]] %in% c("", "NA")] <- df[["gene_id"]][df[["gene_name"]] %in% c("", "NA")]
    # DEG rule (meta.yml): a log2FoldChange of exactly 0 is never a DEG, so every DEG is up or down
    df[["is_deg"]] <- !is.na(df[["padj_num"]]) & df[["padj_num"]] < alpha & !is.na(df[["lfc"]]) & df[["lfc"]] != 0 &
        abs(df[["lfc"]]) >= lfc_threshold
    df
}

has_comparison <- function(row) !(row[["comparison"]] %in% c("", "NA"))

# samples and x-axis groups of a contrast: reference first, then target, then other levels
contrast_samples <- function(row) {
    variable <- row[["variable"]]
    if (!variable %in% names(metadata)) input_error("contrast ", row[["contrast_id"]], ": variable '", variable, "' is not a column of '", basename(metadata_file), "'")
    values <- metadata[[variable]]
    keep <- if (has_comparison(row)) rep(TRUE, n_samples) else values %in% c(row[["reference"]], row[["target"]])
    levels <- c(row[["reference"]], row[["target"]])
    levels <- c(levels[levels %in% values[keep]], setdiff(c_sort(unique(values[keep])), levels))
    list(samples = samples[keep], group = factor(values[keep], levels = levels), variable = variable)
}

describe_contrast <- function(row) {
    if (has_comparison(row)) paste0(row[["contrast_id"]], " (a comparison of model coefficients; variable ", row[["variable"]], ")")
    else paste0(row[["contrast_id"]], " (", row[["target"]], " over ", row[["reference"]], ", ", row[["variable"]], ")")
}

draw_volcano <- function(res, cid, label_ids) {
    df <- res[!is.na(res[["padj_num"]]) & !is.na(res[["lfc"]]), , drop = FALSE]
    positive <- df[["padj_num"]][df[["padj_num"]] > 0]
    floor_value <- if (length(positive) > 0) min(positive) else 1e-300
    df[["y"]] <- -log10(pmax(df[["padj_num"]], floor_value))
    df[["class"]] <- factor(ifelse(df[["is_deg"]] & df[["lfc"]] > 0, "up", ifelse(df[["is_deg"]] & df[["lfc"]] < 0, "down", "not significant")),
                            levels = c("up", "down", "not significant"))
    span <- if (nrow(df) > 0) max(abs(df[["lfc"]])) * 1.08 else 1
    if (!is.finite(span) || span == 0) span <- 1
    top_y <- if (nrow(df) > 0) max(df[["y"]], -log10(alpha)) * 1.08 else -log10(alpha) * 1.5
    p <- ggplot(df, aes(x = .data[["lfc"]], y = .data[["y"]])) +
        geom_point(aes(colour = .data[["class"]]), size = 1.4, alpha = 0.8, show.legend = TRUE) +
        scale_colour_manual(values = c(up = "#B2182B", down = "#2166AC", "not significant" = "grey70"), drop = FALSE, name = NULL) +
        guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
        geom_hline(yintercept = -log10(alpha), linetype = "dashed", colour = "grey40")
    # fold-change lines only for a positive threshold (with 0 there is no fold-change cut-off)
    if (lfc_threshold > 0) p <- p + geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dashed", colour = "grey40")
    p <- p +
        coord_cartesian(xlim = c(-span, span), ylim = c(0, top_y)) +
        labs(title = paste0("Volcano: ", cid), x = "log2 fold change (unshrunk)", y = "-log10 adjusted p-value") +
        theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.position = "top")
    labelled <- df[df[["gene_id"]] %in% label_ids, , drop = FALSE]
    if (nrow(labelled) > 0) {
        p <- p + ggrepel::geom_text_repel(data = labelled, aes(label = .data[["gene_name"]]), size = 3, seed = 1,
                                          max.overlaps = Inf, min.segment.length = 0, box.padding = 0.35)
    }
    if (nrow(df) == 0) p <- p + annotate("text", x = 0, y = top_y / 2, label = "no gene with an adjusted p-value")
    p
}

draw_heatmap <- function(genes, info, cid, matrix_label, mat) {
    z <- mat[genes, info[["samples"]], drop = FALSE]
    z <- t(scale(t(z)))
    z[!is.finite(z)] <- 0
    labels <- unname(gene_name_of[genes])
    ht <- ComplexHeatmap::Heatmap(
        z, name = "row z-score",
        col = circlize::colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B")),
        cluster_rows = length(genes) > 1, cluster_columns = length(info[["samples"]]) > 1,
        row_labels = labels, top_annotation = column_annotation(info[["samples"]]),
        column_title = paste0("Top DEGs: ", cid, " (", matrix_label, ")"),
        row_names_gp = grid::gpar(fontsize = 9), column_names_gp = grid::gpar(fontsize = 9),
        use_raster = FALSE)
    ComplexHeatmap::draw(ht, merge_legend = TRUE)
}

draw_expression <- function(genes, info, title) {
    labels <- unname(gene_name_of[genes])
    duplicated_label <- labels %in% labels[duplicated(labels)]
    labels[duplicated_label] <- paste0(labels[duplicated_label], " (", genes[duplicated_label], ")")
    values <- norm[["values"]][genes, info[["samples"]], drop = FALSE]
    df <- data.frame(
        panel = factor(rep(labels, times = length(info[["samples"]])), levels = labels),
        sample = rep(info[["samples"]], each = length(genes)),
        group = rep(info[["group"]], each = length(genes)),
        value = as.vector(values) + 0.5)
    colours <- level_colours(info[["variable"]])[levels(info[["group"]])]
    # box-and-whisker per group (quartiles, median, whiskers to 1.5 x IQR; computed on the log10
    # scale) without outlier points, then every sample as a jittered point (fixed seed), so no
    # sample is drawn twice
    ggplot(df, aes(x = .data[["group"]], y = .data[["value"]], colour = .data[["group"]])) +
        geom_boxplot(aes(fill = .data[["group"]]), outlier.shape = NA, width = 0.6, alpha = 0.2, linewidth = 0.5) +
        geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 2) +
        scale_colour_manual(values = colours, name = info[["variable"]], drop = FALSE) +
        scale_fill_manual(values = colours, name = info[["variable"]], drop = FALSE) +
        scale_y_log10() +
        facet_wrap(~ panel, ncol = 5, scales = "free_y") +
        labs(title = title, x = info[["variable"]], y = "normalized count + 0.5 (log10 scale)") +
        theme_bw(base_size = 10) +
        theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
}

save_expression_pages <- function(genes, info, cid, which, what) {
    pages <- split(genes, ceiling(seq_along(genes) / 20))
    for (k in seq_along(pages)) {
        page <- pages[[k]]
        rows <- ceiling(length(page) / 5)
        caption <- paste0("Normalized counts (log10 scale, pseudocount 0.5) of ", what, " of ", describe_contrast(contrasts[contrasts[["contrast_id"]] == cid, ]),
                          ": one box-and-whisker plot per ", info[["variable"]], " group (box: quartiles and median; whiskers: ",
                          "the furthest values within 1.5 x IQR) with every sample as a point; page ", k, " of ", length(pages), ".")
        save_figure(function() print_quiet(draw_expression(page, info, paste0(cid, ": ", what, " (page ", k, "/", length(pages), ")"))),
                    paste0(cid, ".gene_expression.", which, ".p", k), paste0("de_plots.gene_expression.", cid, ".", which, "_p", k),
                    "contrast", "gene_expression", if (which == "top") "Top DEG expression" else "Requested gene expression",
                    caption, 11, 1.2 + 2.3 * rows, contrast_id = cid)
    }
}

deg_sets <- list()
n_tested <- 0L
heat_matrix <- if (is.null(vst_bc)) vst[["values"]] else vst_bc[["values"]]
heat_label  <- if (is.null(vst_bc)) "VST" else "batch-corrected VST"
for (r in seq_len(nrow(contrasts))) {
    row <- contrasts[r, ]
    if (!tested[r]) next
    n_tested <- n_tested + 1L
    cid <- row[["contrast_id"]]
    res <- read_results(results_files[match(cid, results_ids)])
    info <- contrast_samples(row)
    degs <- res[res[["is_deg"]], , drop = FALSE]
    degs <- degs[order(degs[["padj_num"]], -abs(degs[["lfc"]]), degs[["gene_id"]], method = "radix"), , drop = FALSE]
    n_up <- sum(degs[["lfc"]] > 0)
    n_down <- sum(degs[["lfc"]] < 0)
    top_ids <- head(degs[["gene_id"]], top_n)
    deg_sets[[cid]] <- c_sort(degs[["gene_id"]])
    counts_text <- paste0(n_up, " up and ", n_down, " down DEGs at ", deg_rule_text)
    log_err("contrast ", cid, ": ", counts_text)

    save_figure(function() print_quiet(draw_volcano(res, cid, union(top_ids, requested_found))),
                paste0(cid, ".volcano"), paste0("de_plots.volcano.", cid), "contrast", "volcano", "Volcano plot",
                paste0("Unshrunk log2 fold change against -log10 adjusted p-value for ", describe_contrast(row), "; ", counts_text,
                       ". Genes with padj NA are not shown; labels mark the top ", min(top_n, nrow(degs)), " DEGs and requested genes."),
                7, 6, contrast_id = cid)

    if (nrow(degs) == 0) {
        warn_nodegs <- c(warn_nodegs, paste0("no_degs:", cid))
        announce(paste0("no_degs:", cid), counts_text)
    }
    heat_genes <- top_ids[top_ids %in% rownames(heat_matrix)]
    if (length(heat_genes) > 0) {
        save_figure(function() draw_heatmap(heat_genes, info, cid, heat_label, heat_matrix),
                    paste0(cid, ".top_deg_heatmap"), paste0("de_plots.top_deg_heatmap.", cid), "contrast", "top_deg_heatmap", "Top DEGs",
                    paste0("Row-centred and scaled ", heat_label, " values of the top ", length(heat_genes), " DEGs (by padj) of ",
                           describe_contrast(row), "; ", counts_text, "."),
                    max(7, 3.5 + 0.3 * length(info[["samples"]])), max(3.5, 2.2 + 0.2 * length(heat_genes)), contrast_id = cid)
        save_expression_pages(top_ids[top_ids %in% rownames(norm[["values"]])], info, cid, "top", "the top DEGs")
    }
    if (length(requested_found) > 0) {
        save_expression_pages(requested_found, info, cid, "requested", "the requested genes")
    }
}

# ---------------------------------------------------------------------------------------------
# Multi contrast: Venn (2 to 4 non-empty sets), UpSet (2 or more)
# ---------------------------------------------------------------------------------------------
non_empty <- deg_sets[vapply(deg_sets, length, integer(1)) > 0]
n_empty <- length(deg_sets) - length(non_empty)
if (n_tested >= 2 && n_empty > 0) {
    warn_sets <- paste0("empty_deg_sets_excluded:", n_empty)
    announce("empty_deg_sets_excluded", paste0(n_empty, " tested contrast(s) without DEGs are left out of the Venn and UpSet figures"))
}
if (length(non_empty) >= 2) {
    sets_text <- paste0(length(non_empty), " contrasts with at least one DEG (", quote_list(names(non_empty)), ")")
    if (length(non_empty) <= 4) {
        draw_venn <- function() {
            p <- ggVennDiagram::ggVennDiagram(unname(non_empty), category.names = names(non_empty), set_size = 3.6, label_size = 3.6) +
                scale_fill_gradient(low = "#F4FAFE", high = "#4981BF") +
                scale_x_continuous(expand = expansion(mult = 0.25)) +
                labs(title = "DEG overlap") +
                theme(plot.title = element_text(face = "bold"), plot.title.position = "plot",
                      plot.margin = margin(12, 24, 12, 24))
            print_quiet(p)
        }
        save_figure(draw_venn, "venn", "de_plots.venn", "multi_contrast", "venn", "DEG overlap (Venn)",
                    paste0("Overlap of the DEG sets (up and down together, by gene_id) of the ", sets_text, "."), 8, 7)
    }
    draw_upset <- function() {
        print_quiet(UpSetR::upset(UpSetR::fromList(non_empty), nsets = length(non_empty), nintersects = NA,
                                  order.by = "freq", sets = rev(names(non_empty)), keep.order = TRUE,
                                  text.scale = 1.3, mainbar.y.label = "DEGs in intersection", sets.x.label = "DEGs per contrast"))
    }
    save_figure(draw_upset, "upset", "de_plots.upset", "multi_contrast", "upset", "DEG overlap (UpSet)",
                paste0("Intersections of the DEG sets (up and down together, by gene_id) of the ", sets_text, "."),
                max(8, 5 + 0.4 * length(non_empty)), 5.5)
}

# ---------------------------------------------------------------------------------------------
# Manifest: eda first, then contrast (row order), then multi_contrast (already in that order,
# except the requested-genes table, which is eda)
# ---------------------------------------------------------------------------------------------
section_rank <- c(eda = 1L, contrast = 2L, multi_contrast = 3L)
ranks <- vapply(artifacts, function(a) section_rank[[a[["section"]]]], integer(1))
artifacts <- artifacts[order(ranks, seq_along(artifacts))]
write_manifest()
write_versions()
