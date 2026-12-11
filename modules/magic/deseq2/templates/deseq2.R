#!/usr/bin/env Rscript

# DESEQ2 (magic): count matrix (optionally with the tximport list), sample metadata and a
# contrasts table to one bundle directory <prefix>.deseq2/ (PLAN.md 6.4 to 6.7, 7.2, 14.6,
# 14.10, 14.11; task 03 brief section 5).
#
# Nextflow renders this file as a template before R runs it: this script therefore uses no
# dollar sign and no backslash of its own. Tab, newline and the regex end anchor come from
# intToUtf8().

invisible(Sys.setlocale("LC_COLLATE", "C"))
set.seed(1)
options(warn = 1, stringsAsFactors = FALSE, mc.cores = 1L)

suppressPackageStartupMessages({
    library(optparse)
    library(jsonlite)
    library(DESeq2)
    library(limma)
})
BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)

TAB    <- intToUtf8(9L)
NL     <- intToUtf8(10L)
DOLLAR <- intToUtf8(36L)

# ---------------------------------------------------------------------------------------------
# Values from Nextflow
# ---------------------------------------------------------------------------------------------
nf_text <- function(x) if (is.null(x) || length(x) == 0 || x %in% c("", "null", "[]")) "" else x

prefix <- nf_text("${task.ext.prefix}")
if (prefix == "") prefix <- "${meta.id}"
analysis_id    <- "${meta.id}"
process_name   <- "${task.process}"
counts_file    <- nf_text("${counts}")
txi_file       <- nf_text("${txi}")
metadata_file  <- nf_text("${metadata}")
contrasts_file <- nf_text("${contrasts}")
args_text      <- nf_text(r"---(${task.ext.args})---")

# ---------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------
input_error <- function(...) {
    cat("DESEQ2 input error: ", ..., NL, sep = "", file = stderr())
    quit(save = "no", status = 1)
}
log_out <- function(...) cat("[deseq2] ", ..., NL, sep = "")
log_err <- function(...) cat("[deseq2] ", ..., NL, sep = "", file = stderr())

full_match <- function(pattern, x) grepl(paste0("^(?:", pattern, ")", DOLLAR), x, perl = TRUE)
ID_PATTERN     <- "[A-Za-z0-9_.-]{1,64}"
COLUMN_PATTERN <- "[A-Za-z][A-Za-z0-9_]*"
VALUE_PATTERN  <- "[A-Za-z0-9_.-]+"
c_sort  <- function(x) sort(x, method = "radix")                       # byte (C-locale) order
c_order <- function(...) order(..., method = "radix", na.last = TRUE)
quote_list <- function(x) paste(x, collapse = ", ")

# Warnings: collected per kind so the manifest order of PLAN.md 14.11 item 13 is fixed
warn_head     <- character(0)   # samples_missing_from_matrix, design_unfittable_after_drop
warn_batch    <- character(0)   # batch_col_missing, batch_correction_skipped_*
warn_fallback <- character(0)   # size_factors_poscounts_fallback, dispersion_fit_fallback, vst_small_matrix_fallback, vst_log2_fallback

announce <- function(code, message, explanation = character(0)) {
    cat("DESEQ2 WARNING: ", code, " - ", message, NL, sep = "", file = stderr())
    for (line in explanation) cat("    ", line, NL, sep = "", file = stderr())
}

DISPERSION_EXPLANATION <- c(
    "The DESeq2 dispersion trend could not be fitted (every gene-wise dispersion estimate lies",
    "within two orders of magnitude of the minimum), so gene-wise dispersion estimates are used",
    "as final dispersions, without shrinkage towards a fitted trend.",
    "Consequence: the p-values of this run are unreliable and typically anti-conservative",
    "(too many genes look significant). This happens on tiny or near-Poisson matrices and",
    "should not occur on a real transcriptome; treat the DE results as exploratory only."
)
LOG2_EXPLANATION <- c(
    "No variance-stabilising transformation could be computed (it needs the dispersion trend),",
    "so the vst table holds log2(normalized counts + 1) instead.",
    "Consequence: this matrix is not variance-stabilised; PCA, sample distances and heatmaps",
    "drawn from it over-weight noisy low-count genes. This should not occur on a real",
    "transcriptome; treat the exploratory figures with caution."
)
POSCOUNTS_EXPLANATION <- c(
    "DESeq2's median-of-ratios size factors need at least one gene with a positive count in",
    "every sample. Here every gene that passes the filter has a zero in at least one sample, so",
    "every fit of this run uses size factors of type poscounts (each gene's geometric mean is",
    "taken over its positive counts) for normalized counts, the VST and the size-factor table.",
    "This is expected for sparse counts (pseudobulk from single-cell or spatial data). On bulk",
    "RNA-seq it usually means that a sample has very few reads; check the samples' read counts."
)
TREND_ERROR_TEXT <- "all gene-wise dispersion estimates are within 2 orders of magnitude"
is_trend_error <- function(e) inherits(e, "error") && grepl(TREND_ERROR_TEXT, conditionMessage(e), fixed = TRUE)

# ---------------------------------------------------------------------------------------------
# Options (ext.args): --key value pairs, plus the flag --allow_missing_samples
# ---------------------------------------------------------------------------------------------
tokens <- if (args_text == "") character(0) else strsplit(trimws(args_text), "[[:space:]]+")[[1]]
option_list <- list(
    make_option("--batch_col",             type = "character", default = NA_character_),
    make_option("--alpha",                 type = "character", default = "0.05"),
    make_option("--lfc_threshold",         type = "character", default = "0"),
    make_option("--shrink",                type = "character", default = "ashr"),
    make_option("--min_count",             type = "character", default = "10"),
    make_option("--min_samples",           type = "character", default = NA_character_),
    make_option("--allow_missing_samples", action = "store_true", default = FALSE),
    make_option("--min_replicates",        type = "character", default = "2"),
    make_option("--sf_type",               type = "character", default = "ratio")
)
parsed <- tryCatch(
    parse_args(OptionParser(option_list = option_list, add_help_option = FALSE),
               args = tokens, positional_arguments = TRUE),
    error = function(e) input_error("cannot parse ext.args '", args_text, "': ", trimws(conditionMessage(e)))
)
if (length(parsed[["args"]]) > 0) {
    input_error("unexpected value(s) in ext.args: ", quote_list(parsed[["args"]]),
                " (options are --key value pairs; --allow_missing_samples takes no value)")
}
opt <- parsed[["options"]]

NUMBER_PATTERN  <- "[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?"
INTEGER_PATTERN <- "[0-9]+"
parse_number <- function(name, lower, lower_inclusive, upper = Inf) {
    text <- opt[[name]]
    value <- if (full_match(NUMBER_PATTERN, text)) as.numeric(text) else NA_real_
    ok <- !is.na(value) && is.finite(value) && value <= upper &&
        (if (lower_inclusive) value >= lower else value > lower)
    if (!ok) input_error("--", name, " must be a number ", if (lower_inclusive) ">= " else "> ", lower,
                         if (is.finite(upper)) paste0(" and <= ", upper) else "", "; got '", text, "'")
    value
}
parse_integer <- function(name, lower) {
    text <- opt[[name]]
    if (!full_match(INTEGER_PATTERN, text) || as.numeric(text) < lower || as.numeric(text) > .Machine[["integer.max"]]) {
        input_error("--", name, " must be an integer >= ", lower, "; got '", text, "'")
    }
    as.integer(text)
}

alpha          <- parse_number("alpha", 0, FALSE, 1)
lfc_threshold  <- parse_number("lfc_threshold", 0, TRUE)
# DEG rule (PLAN.md 14.17 item 6; the same in de/plots, pathway and string/ppi): padj < alpha,
# log2FoldChange neither NA nor 0, |log2FoldChange| >= lfc_threshold; n_up and n_down count the
# DEGs with log2FoldChange > 0 and < 0, so n_up + n_down is the number of DEGs. The text names
# no fold-change cut-off when the threshold is 0.
deg_rule_text <- if (lfc_threshold > 0) paste0("padj < ", alpha, " and |log2FC| >= ", lfc_threshold) else paste0("padj < ", alpha)
min_count      <- parse_integer("min_count", 0)
min_replicates <- parse_integer("min_replicates", 1)
min_samples_opt <- if (is.na(opt[["min_samples"]])) NA_integer_ else parse_integer("min_samples", 1)
allow_missing  <- isTRUE(opt[["allow_missing_samples"]])
shrink         <- opt[["shrink"]]
if (!shrink %in% c("ashr", "apeglm", "none")) input_error("--shrink must be ashr, apeglm or none; got '", shrink, "'")
sf_type <- opt[["sf_type"]]
if (!sf_type %in% c("ratio", "poscounts")) input_error("--sf_type must be ratio or poscounts; got '", sf_type, "'")
batch_col <- opt[["batch_col"]]
if (!is.na(batch_col) && !full_match(COLUMN_PATTERN, batch_col)) {
    input_error("--batch_col '", batch_col, "' is not a valid column name (", COLUMN_PATTERN, ")")
}

# ---------------------------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------------------------
read_text_table <- function(path, what) {
    if (path == "") input_error("no ", what, " file was given")
    name <- basename(path)
    sep <- if (endsWith(name, ".csv")) "," else if (endsWith(name, ".tsv") || endsWith(name, ".txt")) TAB else
        input_error("the ", what, " file '", name, "' must end in .csv (comma-separated) or .tsv (tab-separated)")
    df <- tryCatch(
        utils::read.table(path, header = TRUE, sep = sep, quote = '"', comment.char = "",
                          colClasses = "character", na.strings = character(0), check.names = FALSE,
                          strip.white = TRUE, blank.lines.skip = TRUE),
        error = function(e) input_error("cannot read the ", what, " file '", basename(path), "': ", conditionMessage(e))
    )
    if (anyDuplicated(names(df))) input_error("the ", what, " file has duplicated column names: ", quote_list(unique(names(df)[duplicated(names(df))])))
    df
}

# --- metadata
metadata <- read_text_table(metadata_file, "metadata")
for (col in names(metadata)) {
    if (!full_match(COLUMN_PATTERN, col)) input_error("metadata column name '", col, "' does not match ", COLUMN_PATTERN)
}
for (col in c("sample", "condition")) {
    if (!col %in% names(metadata)) input_error("the metadata has no '", col, "' column")
}
if (nrow(metadata) == 0) input_error("the metadata has no rows")
bad_ids <- metadata[["sample"]][!full_match(ID_PATTERN, metadata[["sample"]])]
if (length(bad_ids) > 0) input_error("metadata sample IDs must match ", ID_PATTERN, ": ", quote_list(bad_ids))
if (anyDuplicated(metadata[["sample"]])) input_error("duplicated metadata sample IDs: ", quote_list(unique(metadata[["sample"]][duplicated(metadata[["sample"]])])))
metadata <- metadata[, c("sample", setdiff(names(metadata), "sample")), drop = FALSE]

# --- contrasts
contrasts <- read_text_table(contrasts_file, "contrasts")
for (col in c("contrast_id", "variable", "reference", "target")) {
    if (!col %in% names(contrasts)) input_error("the contrasts table has no '", col, "' column")
}
if (nrow(contrasts) == 0) input_error("the contrasts table has no rows")
for (col in c("formula", "comparison")) if (!col %in% names(contrasts)) contrasts[[col]] <- rep("", nrow(contrasts))
bad_cids <- contrasts[["contrast_id"]][!full_match(ID_PATTERN, contrasts[["contrast_id"]])]
if (length(bad_cids) > 0) input_error("contrast IDs must match ", ID_PATTERN, ": '", paste(bad_cids, collapse = "', '"), "'")
if (anyDuplicated(contrasts[["contrast_id"]])) input_error("duplicated contrast IDs: ", quote_list(unique(contrasts[["contrast_id"]][duplicated(contrasts[["contrast_id"]])])))

FORMULA_CHARS    <- "[[:space:]]*~[A-Za-z0-9_ +*:]*"
COMPARISON_CHARS <- "[A-Za-z0-9_. +*/()-]+"
formula_terms_of <- function(text) {
    parts <- strsplit(sub("^[[:space:]]*~", "", text), "[ +*:]+")[[1]]
    parts[parts != ""]
}
n_contrasts <- nrow(contrasts)
for (i in seq_len(n_contrasts)) {
    row <- contrasts[i, ]
    cid <- row[["contrast_id"]]
    if (!row[["variable"]] %in% names(metadata) || row[["variable"]] == "sample") {
        input_error("contrast ", cid, ": variable '", row[["variable"]], "' is not a metadata column")
    }
    if (row[["reference"]] == row[["target"]]) input_error("contrast ", cid, ": reference and target are both '", row[["reference"]], "'")
    levels_given <- c_sort(unique(metadata[[row[["variable"]]]]))
    for (side in c("reference", "target")) {
        if (!row[[side]] %in% levels_given) {
            input_error("contrast ", cid, ": ", side, " '", row[[side]], "' is not a level of '", row[["variable"]],
                        "' in the metadata (levels: ", quote_list(levels_given), ")")
        }
    }
    if (row[["formula"]] != "") {
        if (!full_match(FORMULA_CHARS, row[["formula"]])) {
            input_error("contrast ", cid, ": formula '", row[["formula"]], "' must start with '~' and contain only metadata column names, spaces and the characters ~ + * :")
        }
        terms_used <- formula_terms_of(row[["formula"]])
        if (length(terms_used) == 0) input_error("contrast ", cid, ": formula '", row[["formula"]], "' names no metadata column")
        unknown <- setdiff(terms_used, setdiff(names(metadata), "sample"))
        if (length(unknown) > 0) input_error("contrast ", cid, ": formula '", row[["formula"]], "' uses names that are not metadata columns: ", quote_list(unknown))
        if (row[["comparison"]] == "" && !row[["variable"]] %in% terms_used) {
            input_error("contrast ", cid, ": variable '", row[["variable"]], "' does not appear in formula '", row[["formula"]], "'")
        }
    }
    if (row[["comparison"]] != "") {
        if (row[["formula"]] == "") input_error("contrast ", cid, ": comparison '", row[["comparison"]], "' requires a formula")
        if (!full_match(COMPARISON_CHARS, row[["comparison"]])) {
            input_error("contrast ", cid, ": comparison '", row[["comparison"]], "' may contain only coefficient or model-matrix column names, numbers, spaces and + - * / ( )")
        }
    }
}

# --- count matrix (PLAN.md 6.1)
if (counts_file == "") input_error("no count matrix was given")
matrix_df <- tryCatch(
    utils::read.delim(counts_file, header = TRUE, sep = TAB, quote = "", comment.char = "",
                      colClasses = "character", na.strings = character(0), check.names = FALSE),
    error = function(e) input_error("cannot read the count matrix '", basename(counts_file), "': ", conditionMessage(e))
)
for (col in c("gene_id", "gene_name")) if (!col %in% names(matrix_df)) input_error("the count matrix has no '", col, "' column")
matrix_samples <- setdiff(names(matrix_df), c("gene_id", "gene_name"))
if (length(matrix_samples) == 0) input_error("the count matrix has no sample column")
if (anyDuplicated(names(matrix_df))) input_error("the count matrix has duplicated columns: ", quote_list(unique(names(matrix_df)[duplicated(names(matrix_df))])))
if (anyDuplicated(matrix_df[["gene_id"]])) input_error("duplicated gene_id in the count matrix: ", quote_list(head(unique(matrix_df[["gene_id"]][duplicated(matrix_df[["gene_id"]])]), 10)))
if (any(matrix_df[["gene_id"]] == "")) input_error("the count matrix has an empty gene_id")
no_meta <- setdiff(matrix_samples, metadata[["sample"]])
if (length(no_meta) > 0) input_error("count matrix sample(s) without a metadata row: ", quote_list(c_sort(no_meta)))

samples <- c_sort(matrix_samples)
gene_ids_all <- matrix_df[["gene_id"]]
counts_all <- suppressWarnings(vapply(samples, function(s) as.numeric(matrix_df[[s]]), numeric(nrow(matrix_df))))
counts_all <- matrix(counts_all, nrow = nrow(matrix_df), dimnames = list(gene_ids_all, samples))
bad <- which(!is.finite(counts_all) | counts_all < 0, arr.ind = TRUE)
if (nrow(bad) > 0) {
    input_error("counts must be finite and non-negative; first offending value: gene '", gene_ids_all[bad[1, 1]],
                "', sample '", samples[bad[1, 2]], "' ('", matrix_df[[samples[bad[1, 2]]]][bad[1, 1]], "')")
}
gene_name_all <- matrix_df[["gene_name"]]
gene_name_all[is.na(gene_name_all) | gene_name_all == "" | gene_name_all == "NA"] <- gene_ids_all[is.na(gene_name_all) | gene_name_all == "" | gene_name_all == "NA"]
names(gene_name_all) <- gene_ids_all
gene_order <- c_order(gene_ids_all)
n_genes_input <- length(gene_ids_all)

# --- tximport list (optional)
txi <- NULL
input_type <- "counts"
if (txi_file != "") {
    txi <- tryCatch(readRDS(txi_file), error = function(e) input_error("cannot read the txi file '", basename(txi_file), "': ", conditionMessage(e)))
    if (!is.list(txi) || !all(c("abundance", "counts", "length", "countsFromAbundance") %in% names(txi))) {
        input_error("the txi file must hold the tximport list (abundance, counts, length, countsFromAbundance)")
    }
    if (!identical(as.character(txi[["countsFromAbundance"]]), "no")) {
        input_error("txi countsFromAbundance is '", as.character(txi[["countsFromAbundance"]]), "'; it must be 'no' (length offsets need unscaled counts)")
    }
    if (!setequal(rownames(txi[["counts"]]), gene_ids_all) || length(rownames(txi[["counts"]])) != length(gene_ids_all)) {
        input_error("the gene IDs of the txi file differ from those of the count matrix")
    }
    if (!setequal(colnames(txi[["counts"]]), matrix_samples) || ncol(txi[["counts"]]) != length(matrix_samples)) {
        input_error("the sample IDs of the txi file differ from those of the count matrix")
    }
    input_type <- "txi"
}

# --- metadata samples missing from the matrix (PLAN.md 14.10 item 2)
removed <- c_sort(setdiff(metadata[["sample"]], matrix_samples))
if (length(removed) > 0 && !allow_missing) {
    input_error("metadata sample(s) without a column in the count matrix: ", quote_list(removed),
                " (pass --allow_missing_samples to remove them)")
}
metadata_full <- metadata
metadata_used <- metadata[match(samples, metadata[["sample"]]), , drop = FALSE]
rownames(metadata_used) <- NULL
if (length(removed) > 0) {
    code <- paste0("samples_missing_from_matrix:", length(removed))
    warn_head <- c(warn_head, code)
    announce(code, paste0(length(removed), " metadata sample(s) have no column in the count matrix and were removed: ", quote_list(removed)))
}

# ---------------------------------------------------------------------------------------------
# Designs (PLAN.md 6.4 rules 1, 2, 3, 8; 14.6 items 2, 4; 14.10 item 2; 14.11 item 1)
# ---------------------------------------------------------------------------------------------
batch_exists <- !is.na(batch_col) && batch_col %in% names(metadata)
if (!is.na(batch_col) && !batch_exists) {
    warn_batch <- c(warn_batch, "batch_col_missing")
    announce("batch_col_missing", paste0("--batch_col '", batch_col, "' is not a metadata column; default designs use ~ <variable> only"))
}

resolve_formula <- function(row) {
    if (row[["formula"]] != "") return(stats::as.formula(row[["formula"]], env = globalenv()))
    if (batch_exists && row[["variable"]] != batch_col) {
        return(stats::as.formula(paste("~", batch_col, "+", row[["variable"]]), env = globalenv()))
    }
    stats::as.formula(paste("~", row[["variable"]]), env = globalenv())
}
deparse_formula <- function(f) paste(deparse(f, width.cutoff = 500L), collapse = " ")

formulas <- lapply(seq_len(n_contrasts), function(i) resolve_formula(contrasts[i, ]))
keys <- vapply(formulas, deparse_formula, character(1))
group_keys <- unique(keys)
group_formula <- formulas[match(group_keys, keys)]
names(group_formula) <- group_keys
primary_key <- keys[1]

# columns used by a design, plus every contrast variable and the batch column: all become factors
design_vars <- unique(c(unlist(lapply(group_formula, all.vars)), contrasts[["variable"]], if (batch_exists) batch_col))
for (col in design_vars) {
    bad_values <- unique(metadata_full[[col]][!full_match(VALUE_PATTERN, metadata_full[[col]])])
    if (length(bad_values) > 0) input_error("metadata column '", col, "' is used in a design and has values that do not match ", VALUE_PATTERN, ": '", paste(bad_values, collapse = "', '"), "'")
}

# Every design variable is a factor with C-sorted levels, also when it looks numeric (14.11 item 18)
as_design_frame <- function(md) {
    out <- data.frame(row.names = md[["sample"]])
    for (col in design_vars) out[[col]] <- factor(md[[col]], levels = c_sort(unique(md[[col]])))
    out
}

# Fittability of a design on a sample set: NULL when fittable, otherwise the reason
# (kind "level": a factor with one level; "rank": not of full column rank; "df": no residual
# degrees of freedom, so DESeq2 cannot estimate dispersions)
design_problem <- function(f, frame) {
    for (v in all.vars(f)) {
        if (nlevels(droplevels(frame[[v]])) < 2) {
            return(list(kind = "level", term = v, text = paste0("factor '", v, "' has a single level (", levels(droplevels(frame[[v]]))[1], ")")))
        }
    }
    frame[] <- lapply(frame, droplevels)
    mm <- stats::model.matrix(f, frame)
    q <- qr(mm)
    if (q[["rank"]] < ncol(mm)) {
        dependent <- q[["pivot"]][(q[["rank"]] + 1):ncol(mm)]
        labels <- attr(stats::terms(f), "term.labels")
        dep_terms <- unique(labels[attr(mm, "assign")[dependent]])
        return(list(kind = "rank", term = quote_list(dep_terms),
                    text = paste0("the design is not of full rank: column(s) ", quote_list(colnames(mm)[dependent]),
                                  " (term ", quote_list(dep_terms), ") are linear combinations of the other columns, i.e. confounded")))
    }
    if (nrow(mm) <= ncol(mm)) {
        return(list(kind = "df", term = "",
                    text = paste0("the design has ", ncol(mm), " coefficients for ", nrow(mm),
                                  " samples, so it has no residual degrees of freedom (DESeq2 cannot estimate dispersions)")))
    }
    NULL
}

# Rank and residual-df check on the metadata as given, before any removal (14.6 item 4)
frame_full <- as_design_frame(metadata_full)
for (key in group_keys) {
    problem <- design_problem(group_formula[[key]], frame_full)
    if (!is.null(problem)) {
        users <- contrasts[["contrast_id"]][keys == key]
        input_error("design ", key, " (contrast ", quote_list(users), ") cannot be fitted on the metadata as given: ", problem[["text"]],
                    if (problem[["kind"]] == "df") "; it needs more samples than coefficients" else "; it must be of full rank (a term is never dropped silently)")
    }
}

# After removal: a design whose factor lost a level, whose matrix lost full rank or that has no
# residual degrees of freedom left is unfittable (14.11 item 1; user, 2026-12-08)
frame_used <- as_design_frame(metadata_used)
frame_used[] <- lapply(frame_used, droplevels)
group_problem <- setNames(vector("list", length(group_keys)), group_keys)
if (length(removed) > 0) {
    for (key in group_keys) group_problem[key] <- list(design_problem(group_formula[[key]], frame_used))
}

primary_unfittable <- !is.null(group_problem[[primary_key]])
if (primary_unfittable) {
    warn_head <- c(warn_head, "design_unfittable_after_drop")
    announce("design_unfittable_after_drop",
             paste0("the primary design ", primary_key, " cannot be fitted after removing ", quote_list(removed), ": ",
                    group_problem[[primary_key]][["text"]], "; size factors, normalized counts, the VST and the replicate correlations use ~1 instead"))
}

# Per-row resolution state
row_status <- rep("tested", n_contrasts)   # tested | skipped
row_note   <- vector("list", n_contrasts)
row_warn   <- rep(NA_character_, n_contrasts)
for (i in seq_len(n_contrasts)) {
    row <- contrasts[i, ]
    cid <- row[["contrast_id"]]
    problem <- group_problem[[keys[i]]]
    if (!is.null(problem)) {
        row_status[i] <- "skipped"
        row_note[[i]] <- paste0("skipped: design ", keys[i], " is not fittable after removing samples ", quote_list(removed), ": ", problem[["text"]])
        row_warn[i] <- paste0("contrast_skipped_unfittable_design:", cid)
        announce(row_warn[i], paste0("design ", keys[i], " is not fittable after removing ", quote_list(removed), ": ", problem[["text"]]))
        next
    }
    if (row[["comparison"]] != "") {
        row_note[[i]] <- "comparison row: not group-checked for min_replicates or low_replication"
        next
    }
    values <- metadata_used[[row[["variable"]]]]
    n_ref <- sum(values == row[["reference"]])
    n_tgt <- sum(values == row[["target"]])
    if (n_ref < min_replicates || n_tgt < min_replicates) {
        row_status[i] <- "skipped"
        row_note[[i]] <- paste0("skipped: ", row[["reference"]], " has ", n_ref, " samples, ", row[["target"]], " has ", n_tgt, "; min_replicates ", min_replicates)
        row_warn[i] <- paste0("contrast_skipped_low_replicates:", cid)
        announce(row_warn[i], paste0(row[["reference"]], " has ", n_ref, " samples, ", row[["target"]], " has ", n_tgt, "; --min_replicates is ", min_replicates))
    } else if (n_ref < 3 || n_tgt < 3) {
        row_warn[i] <- paste0("low_replication:", cid)
        announce(row_warn[i], paste0(row[["reference"]], " has ", n_ref, " samples, ", row[["target"]], " has ", n_tgt, "; fewer than 3 replicates in a group"))
    }
}

# Default --min_samples: the smallest remaining group of any contrast variable (levels with samples)
group_sizes <- unlist(lapply(unique(contrasts[["variable"]]), function(v) {
    tab <- table(metadata_used[[v]])
    as.integer(tab[tab > 0])
}))
min_samples <- if (is.na(min_samples_opt)) min(group_sizes) else min_samples_opt

# ---------------------------------------------------------------------------------------------
# Gene filter, once, before any fit (on the counts DESeq2 sees: rounded)
# ---------------------------------------------------------------------------------------------
counts_round <- round(counts_all)
keep <- rowSums(counts_round >= min_count) >= min_samples
kept_ids <- gene_ids_all[gene_order][keep[gene_order]]
log_err(length(kept_ids), " of ", n_genes_input, " genes pass the filter (count >= ", min_count, " in >= ", min_samples, " samples)")

# ---------------------------------------------------------------------------------------------
# Size-factor type (PLAN.md 14.18 item 4), decided once, before any fit, for every fit of the run
# ---------------------------------------------------------------------------------------------
# The median of ratios ("ratio") takes each gene's log geometric mean over all samples, so it
# cannot be computed when every gene has a zero in at least one sample. The condition is checked
# on the matrix the fits see: the kept genes and the samples used, with counts rounded as DESeq2
# rounds them (the tximport counts on the txi branch, as DESeqDataSetFromTximport does). Under
# that condition "ratio" falls back to "poscounts". No fit is made when no gene passes the filter,
# so sf_type_used stays NA (null in the manifest) then.
sf_type_used <- NA_character_
sf_fallback <- FALSE
if (length(kept_ids) > 0) {
    fit_counts <- if (is.null(txi)) counts_round[kept_ids, samples, drop = FALSE] else round(txi[["counts"]][kept_ids, samples, drop = FALSE])
    every_gene_has_zero <- all(rowSums(fit_counts == 0) > 0)
    sf_fallback <- sf_type == "ratio" && every_gene_has_zero
    sf_type_used <- if (sf_fallback) "poscounts" else sf_type
    if (sf_fallback) {
        announce("size_factors_poscounts_fallback",
                 paste0("every one of the ", length(kept_ids), " genes that pass the filter has a zero count in at least one sample, ",
                        "so median-of-ratios size factors cannot be computed; size factors of type poscounts are used instead"),
                 POSCOUNTS_EXPLANATION)
    }
    log_err("size factors: type ", sf_type_used, if (sf_fallback) " (fallback from ratio)" else "")
}

# ---------------------------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------------------------
bundle <- paste0(prefix, ".deseq2")
tables_dir <- file.path(bundle, "tables")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
table_path <- function(name) file.path(tables_dir, paste0(prefix, ".", name))

write_tsv <- function(df, path) {
    utils::write.table(df, path, sep = TAB, quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA", eol = NL)
}
matrix_frame <- function(mat) {
    ids <- rownames(mat)
    out <- data.frame(gene_id = ids, gene_name = unname(gene_name_all[ids]), check.names = FALSE)
    cbind(out, as.data.frame(mat[, samples, drop = FALSE], check.names = FALSE))
}
empty_matrix_frame <- function() {
    out <- data.frame(gene_id = character(0), gene_name = character(0), check.names = FALSE)
    for (s in samples) out[[s]] <- numeric(0)
    out
}

artifacts <- list()
add_artifact <- function(kind, path, type, format, section, title, caption, contrast_id = NA_character_) {
    id <- if (is.na(contrast_id)) paste0("deseq2.", kind) else paste0("deseq2.", kind, ".", contrast_id)
    artifacts[[length(artifacts) + 1]] <<- list(
        id = id, type = type, format = format, path = substring(path, nchar(bundle) + 2L),
        section = section, kind = kind, contrast_id = contrast_id, title = title, caption = caption)
}

resolved_columns <- c("contrast_id", "variable", "reference", "target", "formula", "comparison",
                      "resolved_formula", "resolved_as", "shrinkage_used", "note")
summary_columns  <- c("contrast_id", "n_tested", "n_up", "n_down", "alpha", "lfc_threshold")

replicate_groups <- function(norm) {
    variable <- contrasts[["variable"]][1]
    lapply(c_sort(unique(metadata_full[[variable]])), function(level) {
        members <- metadata_used[["sample"]][metadata_used[[variable]] == level]
        value <- NA_real_
        if (length(members) >= 2 && !is.null(norm) && nrow(norm) > 0) {
            r <- suppressWarnings(stats::cor(norm[, members, drop = FALSE], method = "spearman"))
            off <- r[upper.tri(r)]
            if (!any(is.na(off))) value <- min(off)
        }
        list(group = level, n = length(members), min_spearman = value)
    })
}

write_versions <- function() {
    writeLines(c(
        paste0('"', process_name, '":'),
        paste0("    r-base: ", paste(R.version[["major"]], R.version[["minor"]], sep = ".")),
        paste0("    bioconductor-deseq2: ", as.character(utils::packageVersion("DESeq2"))),
        paste0("    bioconductor-limma: ", as.character(utils::packageVersion("limma"))),
        paste0("    bioconductor-apeglm: ", as.character(utils::packageVersion("apeglm"))),
        paste0("    r-ashr: ", as.character(utils::packageVersion("ashr")))
    ), "versions.yml")
}

write_manifest <- function(status, status_reason, contrast_metrics, replicate_correlation, warnings) {
    manifest <- list(
        schema_version = "1.0",
        module = "deseq2",
        analysis_id = analysis_id,
        status = status,
        status_reason = status_reason,
        params = list(
            alpha = alpha,
            lfc_threshold = lfc_threshold,
            shrink = shrink,
            batch_col = batch_col,
            min_count = min_count,
            min_samples = as.integer(min_samples),
            min_replicates = min_replicates,
            allow_missing_samples = allow_missing,
            input_type = input_type,
            sf_type = sf_type
        ),
        artifacts = artifacts,
        metrics = list(
            n_samples = length(samples),
            n_genes = n_genes_input,
            sf_type_used = sf_type_used,
            contrasts = contrast_metrics,
            replicate_correlation = replicate_correlation
        ),
        warnings = I(as.character(warnings))
    )
    json <- jsonlite::toJSON(manifest, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = TRUE)
    writeLines(json, file.path(bundle, "manifest.json"))
}

resolved_table <- function(resolved_formula, resolved_as, shrinkage_used) {
    blank_na <- function(x) ifelse(x == "", NA_character_, x)
    data.frame(
        contrast_id = contrasts[["contrast_id"]],
        variable = contrasts[["variable"]],
        reference = contrasts[["reference"]],
        target = contrasts[["target"]],
        formula = blank_na(contrasts[["formula"]]),
        comparison = blank_na(contrasts[["comparison"]]),
        resolved_formula = resolved_formula,
        resolved_as = resolved_as,
        shrinkage_used = shrinkage_used,
        note = vapply(row_note, function(n) if (is.null(n) || length(n) == 0) NA_character_ else paste(n, collapse = "; "), character(1)),
        check.names = FALSE
    )
}

sample_metadata_frame <- metadata_used

# ---------------------------------------------------------------------------------------------
# Empty: no gene passes the filter (14.6 item 5); no fit is made
# ---------------------------------------------------------------------------------------------
if (length(kept_ids) == 0) {
    log_err("no gene passes the filter; status empty / no_genes_pass_filter")
    write_tsv(empty_matrix_frame(), table_path("normalized_counts.tsv"))
    write_tsv(empty_matrix_frame(), table_path("vst.tsv"))
    write_tsv(sample_metadata_frame, table_path("sample_metadata.tsv"))
    write_tsv(data.frame(sample = character(0), size_factor = numeric(0)), table_path("size_factors.tsv"))
    if (length(removed) > 0) write_tsv(data.frame(sample = removed), table_path("samples_removed.tsv"))
    saveRDS(NULL, file.path(bundle, paste0(prefix, ".dds.rds")))
    # every contrast is listed as skipped (user, 2026-12-08); no new warning code is added
    filter_note <- paste0("skipped: no gene passed the expression filter (count >= ", min_count, " in >= ", min_samples, " samples)")
    for (i in seq_len(n_contrasts)) row_note[[i]] <- c(filter_note, row_note[[i]])
    write_tsv(resolved_table(keys, rep("skipped", n_contrasts), rep(NA_character_, n_contrasts)), table_path("contrasts.resolved.tsv"))
    summary_empty <- as.data.frame(setNames(replicate(length(summary_columns), character(0), simplify = FALSE), summary_columns))
    write_tsv(summary_empty, table_path("de_summary.tsv"))

    add_artifact("normalized_counts", table_path("normalized_counts.tsv"), "table", "tsv", "eda", "Normalized counts", "No gene passed the expression filter.")
    add_artifact("vst", table_path("vst.tsv"), "table", "tsv", "eda", "Variance-stabilised expression", "No gene passed the expression filter.")
    add_artifact("sample_metadata", table_path("sample_metadata.tsv"), "table", "tsv", "eda", "Sample metadata", "Metadata rows used, in matrix column order. No gene passed the expression filter; no fit was made.")
    add_artifact("size_factors", table_path("size_factors.tsv"), "table", "tsv", "eda", "Size factors", "No gene passed the expression filter; no fit was made.")
    if (length(removed) > 0) add_artifact("samples_removed", table_path("samples_removed.tsv"), "table", "tsv", "eda", "Samples removed", "Metadata samples without a column in the count matrix, removed before fitting.")
    add_artifact("dds", file.path(bundle, paste0(prefix, ".dds.rds")), "data", "rds", "eda", "DESeq2 object", "Placeholder (NULL): no gene passed the expression filter, so no model was fitted.")
    add_artifact("contrasts_resolved", table_path("contrasts.resolved.tsv"), "table", "tsv", "multi_contrast", "Resolved contrasts", "One row per input contrast row, in input order; every contrast is skipped because no gene passed the expression filter.")
    add_artifact("de_summary", table_path("de_summary.tsv"), "table", "tsv", "multi_contrast", "DE summary", "No contrast was tested.")
    # conditions that arose before the filter are always recorded (user, 2026-12-08), in the order of
    # PLAN.md 14.11 item 13; rows skipped only because no gene passed the filter get no code
    write_manifest("empty", "no_genes_pass_filter", list(), replicate_groups(NULL),
                   c(warn_head, row_warn[!is.na(row_warn)], warn_batch))
    write_versions()
    quit(save = "no", status = 0)
}

# ---------------------------------------------------------------------------------------------
# Fits
# ---------------------------------------------------------------------------------------------
fit_keys <- group_keys[vapply(group_keys, function(k) k == primary_key || any(row_status[keys == k] == "tested"), logical(1))]
fit_plan <- lapply(fit_keys, function(k) {
    if (k == primary_key && primary_unfittable) list(key = k, formula = stats::as.formula("~ 1", env = globalenv()), stand_in = TRUE)
    else list(key = k, formula = group_formula[[k]], stand_in = FALSE)
})
names(fit_plan) <- fit_keys

append_note <- function(i, text) row_note[[i]] <<- c(row_note[[i]], text)

# base level per variable inside each fit: the first row of the group, in input order, naming it
# whose reference still has samples (rule 8, PLAN.md 14.6 item 2; user, 2026-12-08). Rows passed
# over because their reference has no remaining sample, and the row that sets the level, get a note.
base_setter <- list()   # "<key>|<variable>" -> contrast row index that set the base level
fit_relevels <- function(key) {
    out <- list()
    passed_over <- list()
    for (i in which(keys == key)) {
        v <- contrasts[["variable"]][i]
        if (!is.null(out[[v]]) || !v %in% all.vars(group_formula[[key]])) next
        if (contrasts[["reference"]][i] %in% levels(frame_used[[v]])) {
            out[[v]] <- contrasts[["reference"]][i]
            base_setter[[paste(key, v, sep = "|")]] <<- i
            if (length(passed_over[[v]]) > 0) {
                append_note(i, paste0("the base level of ", v, " in this fit is set by this row because the reference of earlier row(s) ",
                                      quote_list(contrasts[["contrast_id"]][passed_over[[v]]]), " has no remaining samples"))
                for (j in passed_over[[v]]) {
                    append_note(j, paste0("reference level ", contrasts[["reference"]][j], " of ", v, " has no remaining samples; the fit's base level of ",
                                          v, " is ", contrasts[["reference"]][i], ", set by row ", contrasts[["contrast_id"]][i]))
                }
            }
        } else {
            passed_over[[v]] <- c(passed_over[[v]], i)
        }
    }
    out
}

# Size factors of the type used. "ratio" is left to DESeq() (its default, unchanged). "poscounts"
# is DESeq2's own estimateSizeFactors(dds, type = "poscounts"), set before DESeq(), which then
# keeps the pre-existing factors; on both branches, so anyone who repeats that call on the
# published dds.rds gets the same factors. On the txi branch (avgTxLength assay) that is DESeq2
# 1.50's behaviour as it stands: the poscounts geometric means come from the raw counts, the
# ratios from the counts divided by the average transcript lengths (each gene's lengths scaled to
# geometric mean 1), and DESeq2 stores normalization factors, not size factors.
set_size_factors <- function(dds) {
    if (sf_type_used == "ratio") return(estimateSizeFactors(dds))
    estimateSizeFactors(dds, type = "poscounts")
}
# Size factors inside the normalization factors of a txi fit with poscounts. DESeq2 builds them as
# nf[g, s] = L[g, s] * sf[s] / G[g] (L: avgTxLength scaled per gene to geometric mean 1, G[g]: the
# per-gene geometric mean of L[g, ] * sf), with sf of geometric mean 1. So log(nf / L) = log(sf[s])
# - log(G[g]); its column means, centred over the samples, give back sf exactly, read from the fit.
size_factors_in_norm_factors <- function(dds) {
    l <- SummarizedExperiment::assay(dds, "avgTxLength")
    l <- l / exp(rowMeans(log(l)))
    log_sf <- colMeans(log(normalizationFactors(dds) / l))
    exp(log_sf - mean(log_sf))
}

any_dispersion_fallback <- FALSE
run_fit <- function(plan, k, n) {
    log_out("fit ", k, "/", n, ": ", deparse_formula(plan[["formula"]]))
    col_data <- frame_used
    if (!plan[["stand_in"]]) {
        rl <- fit_relevels(plan[["key"]])
        for (v in names(rl)) col_data[[v]] <- stats::relevel(col_data[[v]], ref = rl[[v]])
    }
    if (is.null(txi)) {
        dds <- DESeqDataSetFromMatrix(countData = counts_round[kept_ids, samples, drop = FALSE],
                                      colData = col_data, design = plan[["formula"]])
    } else {
        sub <- txi
        for (el in c("abundance", "counts", "length")) sub[[el]] <- txi[[el]][kept_ids, samples, drop = FALSE]
        dds <- DESeqDataSetFromTximport(sub, colData = col_data, design = plan[["formula"]])
        if (!"avgTxLength" %in% SummarizedExperiment::assayNames(dds)) {
            stop("DESeqDataSetFromTximport attached no avgTxLength assay; length offsets are missing")
        }
    }
    if (sf_type_used == "poscounts") dds <- set_size_factors(dds)
    fitted <- tryCatch(DESeq(dds, parallel = FALSE), error = function(e) e)
    if (inherits(fitted, "error")) {
        if (!is_trend_error(fitted)) stop(fitted)
        if (!any_dispersion_fallback) {
            any_dispersion_fallback <<- TRUE
            announce("dispersion_fit_fallback", paste0("dispersion trend could not be fitted for ", deparse_formula(plan[["formula"]]),
                                                       "; gene-wise dispersion estimates are used as final dispersions"),
                     DISPERSION_EXPLANATION)
        }
        dds <- set_size_factors(dds)
        dds <- estimateDispersionsGeneEst(dds)
        dispersions(dds) <- S4Vectors::mcols(dds)[["dispGeneEst"]]
        fitted <- nbinomWaldTest(dds)
    }
    fitted
}

fits <- list()
for (k in seq_along(fit_plan)) fits[[fit_keys[k]]] <- run_fit(fit_plan[[k]], k, length(fit_plan))
primary_dds <- fits[[primary_key]]

# ---------------------------------------------------------------------------------------------
# Results per contrast (rules 4, 5, 6, 10)
# ---------------------------------------------------------------------------------------------
resolved_as    <- rep("skipped", n_contrasts)
shrinkage_used <- rep(NA_character_, n_contrasts)
warn_apeglm    <- rep(NA_character_, n_contrasts)
warn_nodegs    <- rep(NA_character_, n_contrasts)
contrast_metrics <- list()
summary_rows <- list()
result_files <- character(0)

# model-matrix column of the main effect "variable == target" when the reference is the base level
single_coefficient <- function(dds, variable, target, reference) {
    if (levels(dds[[variable]])[1] != reference) return(NA_character_)
    mm <- stats::model.matrix(design(dds), as.data.frame(SummarizedExperiment::colData(dds)))
    labels <- attr(stats::terms(design(dds)), "term.labels")
    term_index <- match(variable, labels)
    if (is.na(term_index)) return(NA_character_)
    indicator <- as.numeric(dds[[variable]] == target)
    candidates <- which(attr(mm, "assign") == term_index)
    hit <- candidates[vapply(candidates, function(j) isTRUE(all(mm[, j] == indicator)), logical(1))]
    if (length(hit) != 1 || length(resultsNames(dds)) != ncol(mm)) return(NA_character_)
    resultsNames(dds)[hit]
}

for (i in seq_len(n_contrasts)) {
    if (row_status[i] != "tested") next
    row <- contrasts[i, ]
    cid <- row[["contrast_id"]]
    dds <- fits[[keys[i]]]
    f <- design(dds)
    coef_for_apeglm <- NA_character_

    if (row[["comparison"]] == "") {
        res <- results(dds, contrast = c(row[["variable"]], row[["target"]], row[["reference"]]), alpha = alpha)
        resolved_as[i] <- "contrast"
        base <- levels(dds[[row[["variable"]]]])[1]
        if (base != row[["reference"]]) {
            setter <- base_setter[[paste(keys[i], row[["variable"]], sep = "|")]]
            append_note(i, paste0("the fit's reference level of ", row[["variable"]], " is ", base,
                                  if (is.null(setter)) "" else paste0(" (set by row ", contrasts[["contrast_id"]][setter], ")"),
                                  "; computed with results(contrast) from the same fit"))
        }
        labels <- attr(stats::terms(f), "term.labels")
        interacting <- labels[grepl(":", labels, fixed = TRUE) & vapply(strsplit(labels, ":", fixed = TRUE), function(p) row[["variable"]] %in% p, logical(1))]
        if (length(interacting) > 0) {
            others <- setdiff(unique(unlist(strsplit(interacting, ":", fixed = TRUE))), row[["variable"]])
            append_note(i, paste0("interaction formula: effect of ", row[["variable"]], " (", row[["target"]], " vs ", row[["reference"]],
                                  ") at the reference level of ",
                                  paste(vapply(others, function(o) paste0(o, " (", levels(dds[[o]])[1], ")"), character(1)), collapse = ", ")))
        }
        coef_for_apeglm <- single_coefficient(dds, row[["variable"]], row[["target"]], row[["reference"]])
    } else if (row[["comparison"]] %in% resultsNames(dds)) {
        res <- results(dds, name = row[["comparison"]], alpha = alpha)
        resolved_as[i] <- "coefficient"
        coef_for_apeglm <- row[["comparison"]]
    } else {
        mm <- stats::model.matrix(f, as.data.frame(SummarizedExperiment::colData(dds)))
        mm_names <- make.names(colnames(mm))
        parts <- strsplit(row[["comparison"]], "[-+*/() ]+")[[1]]
        parts <- parts[parts != ""]
        unknown <- parts[!(parts %in% mm_names | full_match("[0-9]+([.][0-9]*)?|[.][0-9]+", parts))]
        if (length(unknown) > 0 || length(parts) == 0) {
            input_error("contrast ", cid, ": comparison '", row[["comparison"]], "' is neither a resultsNames() entry (",
                        quote_list(resultsNames(dds)), ") nor an expression over the model-matrix columns (",
                        quote_list(mm_names), "); unknown: ", quote_list(unknown))
        }
        cm <- tryCatch(limma::makeContrasts(contrasts = row[["comparison"]], levels = mm_names),
                       error = function(e) input_error("contrast ", cid, ": comparison '", row[["comparison"]], "' cannot be evaluated: ", conditionMessage(e)))
        vec <- as.numeric(cm[, 1])
        if (length(vec) != length(resultsNames(dds))) stop("model matrix and resultsNames() differ in length for ", deparse_formula(f))
        res <- results(dds, contrast = vec, alpha = alpha)
        resolved_as[i] <- "numeric_contrast"
        append_note(i, paste0("numeric contrast over model-matrix columns: ",
                              paste(paste0(mm_names[vec != 0], " = ", vec[vec != 0]), collapse = ", ")))
    }

    lfc_shrunk <- res[["log2FoldChange"]]
    if (shrink == "none") {
        shrinkage_used[i] <- "none"
    } else if (shrink == "apeglm" && !is.na(coef_for_apeglm)) {
        set.seed(1)
        lfc_shrunk <- lfcShrink(dds, coef = coef_for_apeglm, res = res, type = "apeglm", quiet = TRUE)[["log2FoldChange"]]
        shrinkage_used[i] <- "apeglm"
    } else {
        if (shrink == "apeglm") {
            warn_apeglm[i] <- paste0("apeglm_fallback_ashr:", cid)
            announce(warn_apeglm[i], "apeglm needs a single coefficient of the fit; this row is shrunk with ashr")
        }
        set.seed(1)
        lfc_shrunk <- lfcShrink(dds, res = res, type = "ashr", quiet = TRUE)[["log2FoldChange"]]
        shrinkage_used[i] <- "ashr"
    }

    table <- data.frame(
        gene_id = rownames(res),
        gene_name = unname(gene_name_all[rownames(res)]),
        baseMean = res[["baseMean"]],
        log2FoldChange = res[["log2FoldChange"]],
        lfcSE = res[["lfcSE"]],
        stat = res[["stat"]],
        pvalue = res[["pvalue"]],
        padj = res[["padj"]],
        log2FoldChange_shrunk = lfc_shrunk,
        check.names = FALSE
    )
    table <- table[c_order(table[["padj"]], table[["gene_id"]]), , drop = FALSE]
    for (col in c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "log2FoldChange_shrunk")) {
        table[[col]][!is.finite(table[[col]])] <- NA
    }
    path <- table_path(paste0(cid, ".deseq2.results.tsv"))
    write_tsv(table, path)
    result_files <- c(result_files, path)

    is_deg <- !is.na(table[["padj"]]) & table[["padj"]] < alpha & !is.na(table[["log2FoldChange"]]) & table[["log2FoldChange"]] != 0 &
        abs(table[["log2FoldChange"]]) >= lfc_threshold
    n_up <- sum(is_deg & table[["log2FoldChange"]] > 0)
    n_down <- sum(is_deg & table[["log2FoldChange"]] < 0)
    if (n_up + n_down == 0) {
        warn_nodegs[i] <- paste0("no_degs:", cid)
        announce(warn_nodegs[i], paste0("no gene is a DEG at ", deg_rule_text))
    }
    contrast_metrics[[length(contrast_metrics) + 1]] <- list(
        contrast_id = cid, n_tested = nrow(table), n_up = n_up, n_down = n_down, alpha = alpha, lfc_threshold = lfc_threshold)
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
        contrast_id = cid, n_tested = nrow(table), n_up = n_up, n_down = n_down, alpha = alpha, lfc_threshold = lfc_threshold)

    what <- switch(resolved_as[i],
        contrast = paste0(row[["target"]], " against ", row[["reference"]], " (", row[["variable"]], ")"),
        coefficient = paste0("coefficient ", row[["comparison"]]),
        numeric_contrast = paste0("contrast ", row[["comparison"]], " over model-matrix columns"))
    add_artifact("de_table", path, "table", "tsv", "contrast", paste0("Differential expression: ", cid),
                 paste0("DESeq2 Wald test, ", what, ", design ", keys[i], "; log2FoldChange_shrunk by ", shrinkage_used[i], ". ",
                        n_up, " up, ", n_down, " down at ", deg_rule_text, "."),
                 contrast_id = cid)
}

# ---------------------------------------------------------------------------------------------
# Transformations on the primary fit (rules 3 and 9)
# ---------------------------------------------------------------------------------------------
normalized <- counts(primary_dds, normalized = TRUE)[kept_ids, samples, drop = FALSE]
n_qualifying <- sum(rowMeans(normalized) > 5)
vst_route <- if (n_qualifying >= 1000) "vst" else "varianceStabilizingTransformation"
vst_small <- n_qualifying < 1000
vst_log2 <- FALSE
if (vst_small) {
    announce("vst_small_matrix_fallback", paste0(n_qualifying, " genes have a mean normalized count above 5 (vst() needs 1000); using varianceStabilizingTransformation"))
}
transformed <- tryCatch(
    if (vst_route == "vst") vst(primary_dds, blind = FALSE) else varianceStabilizingTransformation(primary_dds, blind = FALSE),
    error = function(e) e)
if (inherits(transformed, "error")) {
    if (!is_trend_error(transformed)) stop(transformed)
    vst_log2 <- TRUE
    announce("vst_log2_fallback", "no variance-stabilising transformation could be computed; vst table = log2(normalized counts + 1)", LOG2_EXPLANATION)
    vst_mat <- log2(normalized + 1)
} else {
    vst_mat <- SummarizedExperiment::assay(transformed)[kept_ids, samples, drop = FALSE]
}
warn_fallback <- c(if (sf_fallback) "size_factors_poscounts_fallback",
                   if (any_dispersion_fallback) "dispersion_fit_fallback",
                   if (vst_small) "vst_small_matrix_fallback",
                   if (vst_log2) "vst_log2_fallback")

# Batch-corrected VST, for exploration only
vst_corrected <- NULL
if (batch_exists) {
    batch <- droplevels(frame_used[[batch_col]])
    if (nlevels(batch) < 2) {
        warn_batch <- c(warn_batch, "batch_correction_skipped_single_level")
        announce("batch_correction_skipped_single_level", paste0("batch column '", batch_col, "' has one level among the samples used; no batch-corrected VST"))
    } else {
        primary_formula <- group_formula[[primary_key]]
        labels <- attr(stats::terms(primary_formula), "term.labels")
        single_level <- names(frame_used)[vapply(frame_used, function(x) nlevels(droplevels(x)) < 2, logical(1))]
        keep_terms <- labels[vapply(strsplit(labels, ":", fixed = TRUE), function(p) !any(p %in% c(batch_col, single_level)), logical(1))]
        protected <- if (length(keep_terms) == 0) stats::as.formula("~ 1", env = globalenv()) else stats::reformulate(keep_terms)
        design_protected <- stats::model.matrix(protected, frame_used)
        batch_columns <- stats::model.matrix(~ batch)[, -1, drop = FALSE]
        combined <- cbind(design_protected, batch_columns)
        if (qr(combined)[["rank"]] < ncol(combined)) {
            warn_batch <- c(warn_batch, "batch_correction_skipped_confounded")
            announce("batch_correction_skipped_confounded", paste0("batch column '", batch_col, "' is confounded with the protected design ",
                                                                  deparse_formula(protected), "; no batch-corrected VST"))
        } else {
            vst_corrected <- limma::removeBatchEffect(vst_mat, batch = batch, design = design_protected)
            vst_corrected_caption <- paste0("limma::removeBatchEffect on the vst table, batch = ", batch_col, ", protected design ",
                                            deparse_formula(protected), ". For exploration and plots only; never used for testing.")
        }
    }
}

# ---------------------------------------------------------------------------------------------
# Tables and manifest
# ---------------------------------------------------------------------------------------------
write_tsv(matrix_frame(normalized), table_path("normalized_counts.tsv"))
write_tsv(matrix_frame(vst_mat), table_path("vst.tsv"))
if (!is.null(vst_corrected)) write_tsv(matrix_frame(vst_corrected), table_path("vst_batch_corrected.tsv"))
write_tsv(sample_metadata_frame, table_path("sample_metadata.tsv"))
size_factors <- if (input_type == "txi" && sf_type_used == "ratio") {
    DESeq2::estimateSizeFactorsForMatrix(counts(primary_dds) / SummarizedExperiment::assay(primary_dds, "avgTxLength"))
} else if (input_type == "txi") {
    # read back from the fit's normalization factors (DESeq2's estimateSizeFactors, type poscounts)
    size_factors_in_norm_factors(primary_dds)
} else {
    sizeFactors(primary_dds)
}
write_tsv(data.frame(sample = samples, size_factor = unname(size_factors[samples])), table_path("size_factors.tsv"))
if (length(removed) > 0) write_tsv(data.frame(sample = removed), table_path("samples_removed.tsv"))
saveRDS(primary_dds, file.path(bundle, paste0(prefix, ".dds.rds")))

resolved_formula_col <- keys
write_tsv(resolved_table(resolved_formula_col, resolved_as, shrinkage_used), table_path("contrasts.resolved.tsv"))
summary_df <- if (length(summary_rows) > 0) do.call(rbind, summary_rows) else
    as.data.frame(setNames(replicate(length(summary_columns), character(0), simplify = FALSE), summary_columns))
write_tsv(summary_df, table_path("de_summary.tsv"))

primary_label <- if (primary_unfittable) "~1 (stand-in: the primary design is not fittable after sample removal)" else primary_key
vst_caption <- if (vst_log2) {
    "log2(normalized counts + 1): no variance-stabilising transformation could be computed. Not variance-stabilised."
} else if (vst_small) {
    paste0("varianceStabilizingTransformation (fewer than 1000 genes with mean normalized count above 5), blind = FALSE, design ", primary_label, ".")
} else {
    paste0("vst(), blind = FALSE, design ", primary_label, ".")
}
add_artifact("normalized_counts", table_path("normalized_counts.tsv"), "table", "tsv", "eda", "Normalized counts",
             paste0("Counts divided by DESeq2 ", if (input_type == "txi") "normalization factors (tximport length offsets)" else "size factors", "; genes passing the filter."))
add_artifact("vst", table_path("vst.tsv"), "table", "tsv", "eda", "Variance-stabilised expression", vst_caption)
if (!is.null(vst_corrected)) add_artifact("vst_batch_corrected", table_path("vst_batch_corrected.tsv"), "table", "tsv", "eda", "Batch-corrected VST", vst_corrected_caption)
add_artifact("sample_metadata", table_path("sample_metadata.tsv"), "table", "tsv", "eda", "Sample metadata", "Metadata rows used, in matrix column order.")
sf_caption <- if (sf_type_used == "ratio") {
    if (input_type == "txi") "Median-of-ratios size factors of counts divided by average transcript length." else "DESeq2 median-of-ratios size factors."
} else {
    paste0(if (input_type == "txi") paste0("DESeq2 size factors of type poscounts with tximport length offsets, as held in the fit's normalization factors: ",
                                           "median of ratios of counts divided by average transcript length to each gene's geometric mean over its positive raw counts, scaled to geometric mean 1.")
           else "DESeq2 size factors of type poscounts: median of ratios to each gene's geometric mean over its positive counts, scaled to geometric mean 1.",
           if (sf_fallback) " Used instead of the median of ratios because every gene has a zero count in at least one sample." else "")
}
add_artifact("size_factors", table_path("size_factors.tsv"), "table", "tsv", "eda", "Size factors", sf_caption)
if (length(removed) > 0) add_artifact("samples_removed", table_path("samples_removed.tsv"), "table", "tsv", "eda", "Samples removed",
                                      "Metadata samples without a column in the count matrix, removed before fitting.")
add_artifact("dds", file.path(bundle, paste0(prefix, ".dds.rds")), "data", "rds", "eda", "DESeq2 object",
             paste0("DESeqDataSet of the primary fit, design ", primary_label, "."))
add_artifact("contrasts_resolved", table_path("contrasts.resolved.tsv"), "table", "tsv", "multi_contrast", "Resolved contrasts",
             "One row per input contrast row, in input order.")
add_artifact("de_summary", table_path("de_summary.tsv"), "table", "tsv", "multi_contrast", "DE summary", "Tested contrasts only.")

# DE tables first, as in the shared fixtures
is_de <- vapply(artifacts, function(a) a[["kind"]] == "de_table", logical(1))
artifacts <- c(artifacts[is_de], artifacts[!is_de])

warnings_out <- c(warn_head, row_warn[!is.na(row_warn)], warn_batch, warn_fallback,
                  unlist(lapply(seq_len(n_contrasts), function(i) c(warn_apeglm[i], warn_nodegs[i]))))
warnings_out <- unique(warnings_out[!is.na(warnings_out)])

n_tested_rows <- sum(row_status == "tested")
status <- if (n_tested_rows > 0) "ok" else "empty"
status_reason <- if (status == "ok") NA_character_ else "no_contrasts_testable"
if (status == "empty") log_err("no contrast could be tested; status empty / no_contrasts_testable")
write_manifest(status, status_reason, contrast_metrics, replicate_groups(normalized), warnings_out)
write_versions()
log_err("done: ", n_tested_rows, " of ", n_contrasts, " contrasts tested, ", length(fit_plan), " fit(s)")
