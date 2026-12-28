#!/usr/bin/env Rscript

# SC_SOUPX (magic): ambient RNA of one capture estimated and removed with SoupX. The ambient
# profile comes from the unfiltered object, the contamination fraction from SoupX's autoEstCont on
# a quick clustering of the called cells made here. The denoised counts of the called cells, and
# nothing else, go to <prefix>.denoised.h5ad (the barcodes and genes of the filtered object, in its
# order), the figures to <prefix>.ambient_summary.json. The input objects are only read. When
# autoEstCont cannot estimate the fraction, no carrier is written, the summary says why and the exit
# status is 0. Every other failure fails the task.
#
# SoupX gives fractional counts; --round_to_int true uses its own random rounding.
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
    library(SoupX)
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
    cat("SC_SOUPX: capture ", capture, ": ", ..., NL, sep = "", file = stderr())
    quit(save = "no", status = 1)
}

# ---------------------------------------------------------------------------------------------
# Options (ext.args): --key value pairs
# ---------------------------------------------------------------------------------------------
opt <- list(seed = "42", round_to_int = "false")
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
# SoupX
# ---------------------------------------------------------------------------------------------
# Words of a fault of the machine or the software in an R error: such an error is never a failed
# estimate and fails the task.
FAULTS <- c("there is no package called", "could not find function", "unable to load shared object", "cannot allocate",
            "No space left on device")
estimate_error <- function(e) {
    text <- conditionMessage(e)
    if (inherits(e, "packageNotFoundError") || any(vapply(FAULTS, grepl, logical(1), x = text, fixed = TRUE))) {
        input_error("SoupX could not run: ", text)
    }
    e
}

# log-normalised counts, PCA of the 2,000 most variable genes, Louvain communities of the shared
# nearest-neighbour graph
quick_clusters <- function(cells) {
    if (ncol(cells) < 3) return(rep("1", ncol(cells)))
    set.seed(seed)
    object <- scuttle::logNormCounts(SingleCellExperiment(list(counts = cells)))
    pca <- scater::calculatePCA(object, ncomponents = min(30L, dim(cells) - 1L), ntop = 2000L)
    graph <- bluster::NNGraphParam(k = min(20L, ncol(cells) - 1L), type = "jaccard", cluster.fun = "louvain")
    as.character(bluster::clusterRows(pca, graph))
}

called   <- read_counts(filtered_file, "filtered")
counts   <- called[["counts"]]
warnings <- character(0)
skip_reason <- NA_character_
estimate <- NULL
denoised <- NULL
settings <- list(round_to_int = round_to_int)

if (ncol(counts) == 0) {
    skip_reason <- "no_called_cells"
    warnings    <- "no_called_cells"
    denoised    <- counts
} else {
    if (unfiltered_file == "") {
        input_error("SoupX needs the unfiltered object (every barcode, empty droplets included), and ",
                    "this capture has none; choose another ambient method for it")
    }
    all_barcodes <- read_unfiltered(unfiltered_file, counts)
    # a called cell without RNA counts has nothing to remove, and cannot be normalised
    counted <- colSums(counts) > 0
    cells   <- counts[, counted, drop = FALSE]
    clusters <- quick_clusters(cells)
    channel  <- setClusters(SoupChannel(all_barcodes, cells), setNames(clusters, colnames(cells)))
    # nothing but the estimate itself is caught
    notes   <- character(0)
    channel <- tryCatch(
        withCallingHandlers(autoEstCont(channel, doPlot = FALSE), warning = function(w) {
            notes <<- c(notes, conditionMessage(w))
            invokeRestart("muffleWarning")
        }),
        error = estimate_error
    )
    if (inherits(channel, "error")) {
        skip_reason <- "soupx_estimate_failed"
        warnings    <- "soupx_estimate_failed"
        estimate    <- list(message = conditionMessage(channel), notes = as.list(notes))
    } else {
        estimate <- list(
            contamination_fraction = channel[["fit"]][["rhoEst"]],
            clusters               = length(unique(clusters)),
            notes                  = as.list(notes)
        )
        set.seed(seed)
        cleaned  <- as(as(adjustCounts(channel, roundToInt = round_to_int, verbose = 0), "CsparseMatrix"), "generalMatrix")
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
    if (any(!is.finite(denoised@x)) || any(denoised@x < 0)) input_error("SoupX gave counts that are negative or not finite")
    write_carrier(denoised)
    figures <- removal_figures(counts, denoised, called[["symbols"]])
}
summary <- c(
    list(
        capture_id = capture, method = "soupx", skipped = !is.na(skip_reason), skip_reason = skip_reason,
        seed = seed, settings = settings, estimate = estimate, cells = ncol(counts), genes = nrow(counts)
    ),
    figures,
    list(warnings = as.list(warnings))
)
writeLines(
    toJSON(summary, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = 2),
    paste0(prefix, ".ambient_summary.json")
)
for (code in warnings) cat("SC_SOUPX WARNING: capture ", capture, ": ", code, NL, sep = "", file = stderr())

version_of <- function(package) as.character(packageVersion(package))
writeLines(c(
    paste0('"', process_name, '":'),
    paste0("    r-base: ", R.version[["major"]], ".", R.version[["minor"]]),
    paste0("    r-soupx: ", version_of("SoupX")),
    paste0("    bioconductor-anndatar: ", version_of("anndataR"))
), "versions.yml")
