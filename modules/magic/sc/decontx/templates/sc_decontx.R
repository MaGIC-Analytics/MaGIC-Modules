#!/usr/bin/env Rscript

# SC_DECONTX (magic): ambient RNA of one capture estimated and removed with celda's decontX. The
# ambient profile comes from the unfiltered object (its barcodes that are not called cells) when
# there is one, else from the cells themselves. The denoised counts of the called cells, and
# nothing else, go to <prefix>.denoised.h5ad (the barcodes and genes of the filtered object, in its
# order), the figures to <prefix>.ambient_summary.json. The input objects are only read.
#
# A capture with fewer called cells than --min_cells (decontX's embedding needs 15), or one the
# decontX() call itself cannot handle, gets no carrier: a warning, the reason in the summary, exit
# status 0. Every other failure fails the task.
#
# decontX gives fractional counts; --round_to_int true rounds each up with the probability of its
# fraction, otherwise down, so that sums stay the same on average.
#
# Nextflow renders this file as a template before R runs it: this script therefore uses no
# dollar sign and no backslash of its own.

invisible(Sys.setlocale("LC_COLLATE", "C"))
options(warn = 1, stringsAsFactors = FALSE, mc.cores = 1L)

suppressPackageStartupMessages({
    library(Matrix)
    library(SingleCellExperiment)
    library(anndataR)
    library(jsonlite)
    library(celda)
})

NL <- intToUtf8(10L)

# ---------------------------------------------------------------------------------------------
# Values from Nextflow
# ---------------------------------------------------------------------------------------------
capture         <- "${meta.id}"
prefix          <- "${prefix}"
process_name    <- "${task.process}"
filtered_file   <- "${filtered}"
unfiltered_file <- "${unfiltered}"
args_text       <- r"---(${task.ext.args ?: ''})---"

COUNTS    <- "raw_counts"
TOP_GENES <- 20L

input_error <- function(...) {
    cat("SC_DECONTX: capture ", capture, ": ", ..., NL, sep = "", file = stderr())
    quit(save = "no", status = 1)
}

# ---------------------------------------------------------------------------------------------
# Options (ext.args): --key value pairs
# ---------------------------------------------------------------------------------------------
opt <- list(seed = "42", round_to_int = "false", max_iter = "500", min_cells = "15")
tokens <- strsplit(trimws(args_text), "[[:space:]]+")[[1]]
tokens <- tokens[nzchar(tokens)]
if (length(tokens) %% 2 != 0) input_error("ext.args must be --key value pairs; got '", args_text, "'")
for (i in seq_len(length(tokens) / 2)) {
    key <- sub("^--", "", tokens[2 * i - 1])
    if (!startsWith(tokens[2 * i - 1], "--") || !key %in% names(opt)) {
        input_error("unknown option '", tokens[2 * i - 1], "'; the options are ", paste0("--", names(opt), collapse = ", "))
    }
    opt[[key]] <- tokens[2 * i]
}
whole_number <- function(name, lower) {
    value <- suppressWarnings(as.numeric(opt[[name]]))
    if (is.na(value) || value != round(value) || value < lower || value > .Machine[["integer.max"]]) {
        input_error("--", name, " must be a whole number of at least ", lower, "; got '", opt[[name]], "'")
    }
    as.integer(value)
}
flag <- function(name) {
    if (!opt[[name]] %in% c("true", "false")) input_error("--", name, " must be true or false; got '", opt[[name]], "'")
    opt[[name]] == "true"
}
seed         <- whole_number("seed", 0)
round_to_int <- flag("round_to_int")
max_iter     <- whole_number("max_iter", 1)
min_cells    <- whole_number("min_cells", 1)

# ---------------------------------------------------------------------------------------------
# Objects: counts are kept as genes x cells (dgCMatrix) in R
# ---------------------------------------------------------------------------------------------
read_counts <- function(path, label) {
    object <- tryCatch(read_h5ad(path, as = "InMemoryAnnData"), error = function(e) {
        input_error("the ", label, " object (", path, ") cannot be read as .h5ad: ", conditionMessage(e))
    })
    layers <- object[["layers"]]
    if (!COUNTS %in% names(layers)) input_error("the ", label, " object (", path, ") has no layer '", COUNTS, "'")
    counts <- as(as(as(t(layers[[COUNTS]]), "CsparseMatrix"), "generalMatrix"), "dMatrix")
    dimnames(counts) <- list(object[["var_names"]], object[["obs_names"]])
    symbols <- object[["var"]][["gene_symbol"]]
    list(counts = counts, symbols = if (is.null(symbols)) rownames(counts) else as.character(symbols))
}

read_unfiltered <- function(path, called) {
    counts <- read_counts(path, "unfiltered")[["counts"]]
    if (!identical(rownames(counts), rownames(called))) {
        input_error("the filtered and the unfiltered object do not have the same genes in the same order")
    }
    if (!all(colnames(called) %in% colnames(counts)) || any(counts[, colnames(called), drop = FALSE] != called)) {
        input_error("the called cells of the filtered object are not in the unfiltered object with the same counts")
    }
    counts
}

# the denoised counts and the two indexes, nothing else; x_mapping puts them in X
write_carrier <- function(denoised) {
    carrier <- as_AnnData(
        SingleCellExperiment(list(denoised = denoised)), x_mapping = "denoised",
        layers_mapping = FALSE, obs_mapping = FALSE, var_mapping = FALSE, obsm_mapping = FALSE,
        varm_mapping = FALSE, obsp_mapping = FALSE, varp_mapping = FALSE, uns_mapping = FALSE
    )
    write_h5ad(carrier, paste0(prefix, ".denoised.h5ad"), compression = "gzip")
}

# what the carrier changed, measured on the matrix it holds
removal_figures <- function(raw, denoised, symbols) {
    before <- colSums(raw)
    after  <- colSums(denoised)
    per_cell <- ((before - after) / before)[before > 0]
    gene_before  <- rowSums(raw)
    gene_removed <- gene_before - rowSums(denoised)
    top <- head(order(-gene_removed, method = "radix"), TOP_GENES)
    top <- top[gene_removed[top] > 0]
    excess <- (denoised - raw)@x
    excess <- excess[excess > 0]
    list(
        counts_before    = round(sum(before), 3),
        counts_after     = round(sum(after), 3),
        fraction_removed = if (sum(before) > 0) round((sum(before) - sum(after)) / sum(before), 6) else NA,
        fraction_removed_per_cell = if (length(per_cell) > 0) {
            list(min = round(min(per_cell), 6), median = round(median(per_cell), 6), max = round(max(per_cell), 6))
        } else NA,
        entries_above_raw = length(excess),
        largest_excess    = if (length(excess) > 0) round(max(excess), 6) else 0,
        is_integer        = all(denoised@x == round(denoised@x)),
        top_removed_genes = lapply(top, function(i) list(
            gene_id          = rownames(raw)[i],
            gene_symbol      = symbols[i],
            counts_before    = round(gene_before[[i]], 3),
            counts_removed   = round(gene_removed[[i]], 3),
            fraction_removed = round(gene_removed[[i]] / gene_before[[i]], 6)
        ))
    )
}

# ---------------------------------------------------------------------------------------------
# decontX
# ---------------------------------------------------------------------------------------------
# Words of a fault of the machine or the software in an R error: such an error is never a failed
# estimate and fails the task.
FAULTS <- c("there is no package called", "could not find function", "unable to load shared object", "cannot allocate",
            "No space left on device")
estimate_error <- function(e) {
    text <- conditionMessage(e)
    if (inherits(e, "packageNotFoundError") || any(vapply(FAULTS, grepl, logical(1), x = text, fixed = TRUE))) {
        input_error("decontX could not run: ", text)
    }
    e
}

called   <- read_counts(filtered_file, "filtered")
counts   <- called[["counts"]]
has_raw  <- unfiltered_file != ""
warnings <- character(0)
skip_reason <- NA_character_
estimate <- NULL
denoised <- NULL
settings <- list(round_to_int = round_to_int, max_iter = max_iter, min_cells = min_cells, background = if (has_raw) "unfiltered" else "none")

if (ncol(counts) == 0) {
    skip_reason <- "no_called_cells"
    warnings    <- "no_called_cells"
    denoised    <- counts
} else {
    background <- NULL
    if (has_raw) {
        all_barcodes <- read_unfiltered(unfiltered_file, counts)
        background   <- all_barcodes[, !colnames(all_barcodes) %in% colnames(counts), drop = FALSE]
        if (sum(background) == 0) {
            background <- NULL
            settings[["background"]] <- "none"
            warnings <- c(warnings, "no_background_barcodes")
        }
    }
    # a called cell without RNA counts has nothing to remove, and decontX refuses it
    counted <- colSums(counts) > 0
    cells   <- counts[, counted, drop = FALSE]
    result  <- NULL
    if (ncol(cells) >= min_cells) {
        # nothing but the estimate itself is caught
        result <- tryCatch(
            decontX(cells, background = background, maxIter = max_iter, seed = seed),
            error = estimate_error
        )
    }
    if (is.null(result)) {
        skip_reason <- "too_few_called_cells"
        warnings    <- c(warnings, "too_few_called_cells")
        estimate    <- list(message = paste0(ncol(cells), " called cells with counts; --min_cells asks for ", min_cells))
    } else if (inherits(result, "error")) {
        skip_reason <- "decontx_estimate_failed"
        warnings    <- c(warnings, "decontx_estimate_failed")
        estimate    <- list(message = conditionMessage(result))
    } else {
        contamination <- result[["contamination"]]
        iterations    <- result[["estimates"]][[1]][["iteration"]]
        estimate <- list(
            contamination_median = round(median(contamination), 6),
            contamination_max    = round(max(contamination), 6),
            clusters             = length(unique(result[["z"]])),
            iterations           = iterations
        )
        cleaned <- as(as(result[["decontXcounts"]], "CsparseMatrix"), "generalMatrix")
        if (round_to_int) {
            set.seed(seed)
            whole     <- floor(cleaned@x)
            cleaned@x <- whole + rbinom(length(whole), 1, cleaned@x - whole)
        }
        denoised <- counts
        if (all(counted)) denoised <- cleaned else denoised[, counted] <- cleaned
    }
}

# ---------------------------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------------------------
if (is.null(denoised)) {
    figures <- list(
        counts_before = round(sum(counts), 3), counts_after = NA, fraction_removed = NA,
        fraction_removed_per_cell = NA, entries_above_raw = NA, largest_excess = NA, is_integer = NA,
        top_removed_genes = list()
    )
} else {
    denoised <- drop0(as(as(denoised, "CsparseMatrix"), "generalMatrix"))
    dimnames(denoised) <- dimnames(counts)
    if (any(!is.finite(denoised@x)) || any(denoised@x < 0)) input_error("decontX gave counts that are negative or not finite")
    write_carrier(denoised)
    figures <- removal_figures(counts, denoised, called[["symbols"]])
}
summary <- c(
    list(
        capture_id = capture, method = "decontx", skipped = !is.na(skip_reason), skip_reason = skip_reason,
        seed = seed, settings = settings, estimate = estimate, cells = ncol(counts), genes = nrow(counts)
    ),
    figures,
    list(warnings = as.list(warnings))
)
writeLines(
    toJSON(summary, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = 2),
    paste0(prefix, ".ambient_summary.json")
)
for (code in warnings) cat("SC_DECONTX WARNING: capture ", capture, ": ", code, NL, sep = "", file = stderr())

version_of <- function(package) as.character(packageVersion(package))
writeLines(c(
    paste0('"', process_name, '":'),
    paste0("    r-base: ", R.version[["major"]], ".", R.version[["minor"]]),
    paste0("    bioconductor-celda: ", version_of("celda")),
    paste0("    bioconductor-anndatar: ", version_of("anndataR"))
), "versions.yml")
