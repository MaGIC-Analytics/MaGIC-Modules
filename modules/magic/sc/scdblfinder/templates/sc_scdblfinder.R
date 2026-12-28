#!/usr/bin/env Rscript

# SC_SCDBLFINDER (magic): doublets of one capture called with scDblFinder on the unmodified counts of
# the called cells. Writes <prefix>.scdblfinder.tsv, one row per called cell with its score and
# call, and <prefix>.scdblfinder_summary.json. The input object is only read and nothing is filtered.
#
# scDblFinder trains a gradient-boosted classifier inside a tryCatch() that keeps a provisional
# score, the mean of two of the classifier's inputs, when the training fails, and says nothing.
# With xgboost 3.4 the training always fails, because scDblFinder 1.24.10 passes
# early_stopping_rounds without evaluation data, which xgboost now refuses. This script leaves
# that one argument out, passes the seed and the number of threads on (xgboost() otherwise takes
# seed 0 and every core), and counts the trainings, so that a provisional score is never
# reported as scDblFinder's.
#
# How a capture can end:
#   - with scores and calls;
#   - without called cells: a table without rows, no model run;
#   - with fewer cells than --min_cells, or when the scDblFinder() call itself fails or leaves no cell
#     to train its classifier on: a row per cell without score or call, a warning, the reason in the
#     summary;
#   - any other failure fails the task, also a classifier that was not trained for another reason, or
#     for none that is known.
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
    library(BiocParallel)
    library(scDblFinder)
})

NL  <- intToUtf8(10L)
TAB <- intToUtf8(9L)

# ---------------------------------------------------------------------------------------------
# Values from Nextflow
# ---------------------------------------------------------------------------------------------
capture       <- "${meta.id}"
prefix        <- "${prefix}"
process_name  <- "${task.process}"
filtered_file <- "${filtered}"
known_file    <- "${known_doublets}"
task_cpus     <- as.integer("${task.cpus}")
args_text     <- r"---(${task.ext.args ?: ''})---"

COUNTS <- "raw_counts"

input_error <- function(...) {
    cat("SC_SCDBLFINDER: capture ", capture, ": ", ..., NL, sep = "", file = stderr())
    quit(save = "no", status = 1)
}

# ---------------------------------------------------------------------------------------------
# Options (ext.args): --key value pairs
# ---------------------------------------------------------------------------------------------
opt <- list(
    seed = "42", threads = "1", dbr_per1k = "0.008", dbr = "", dbr_sd = "", known_use = "discard", min_cells = "100"
)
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
share <- function(name) {
    if (opt[[name]] == "") return(NULL)
    value <- suppressWarnings(as.numeric(opt[[name]]))
    if (is.na(value) || value < 0 || value > 1) {
        input_error("--", name, " must be a number from 0 to 1; got '", opt[[name]], "'")
    }
    value
}
seed      <- whole_number("seed", 0)
threads   <- whole_number("threads", 1)
min_cells <- whole_number("min_cells", 1)
dbr       <- share("dbr")
dbr_sd    <- share("dbr_sd")
dbr_per1k <- share("dbr_per1k")
known_use <- opt[["known_use"]]
if (!known_use %in% c("discard", "positive")) input_error("--known_use must be discard or positive; got '", known_use, "'")
if (threads > task_cpus) input_error("--threads (", threads, ") is more than the ", task_cpus, " CPUs of the task")

# ---------------------------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------------------------
# genes x cells
read_counts <- function(path) {
    object <- tryCatch(read_h5ad(path, as = "InMemoryAnnData"), error = function(e) {
        input_error("the filtered object (", path, ") cannot be read as .h5ad: ", conditionMessage(e))
    })
    layers <- object[["layers"]]
    if (!COUNTS %in% names(layers)) input_error("the filtered object (", path, ") has no layer '", COUNTS, "'")
    counts <- as(as(as(t(layers[[COUNTS]]), "CsparseMatrix"), "generalMatrix"), "dMatrix")
    dimnames(counts) <- list(object[["var_names"]], object[["obs_names"]])
    counts
}

read_known <- function(path) {
    table <- tryCatch(
        read.delim(path, colClasses = "character", quote = "", comment.char = "", check.names = FALSE),
        error = function(e) input_error("the table of known doublets (", path, ") cannot be read: ", conditionMessage(e))
    )
    if (!"barcode" %in% names(table)) input_error("the table of known doublets (", path, ") has no column 'barcode'")
    unique(table[["barcode"]])
}

# ---------------------------------------------------------------------------------------------
# scDblFinder
# ---------------------------------------------------------------------------------------------
# Words of a fault of the machine or the software in an R error: such an error is never a failed
# estimate and fails the task.
FAULTS <- c("there is no package called", "could not find function", "unable to load shared object", "cannot allocate",
            "bad_alloc", "No space left on device")
estimate_error <- function(e) {
    text <- conditionMessage(e)
    if (inherits(e, "packageNotFoundError") || any(vapply(FAULTS, grepl, logical(1), x = text, fixed = TRUE))) {
        input_error("scDblFinder could not run: ", text)
    }
    e
}

NO_TRAINING_SET <- "scDblFinder left no cell to train its classifier on"
trainings <- 0L
training_error <- NULL
train <- getFromNamespace(".xgbtrain", "scDblFinder")
environment(train) <- list2env(
    list(xgboost = function(..., early_stopping_rounds) xgboost::xgboost(..., nthreads = threads, seed = seed)),
    parent = asNamespace("scDblFinder")
)
assignInNamespace(".xgbtrain", function(d2, ...) {
    result <- tryCatch({
        # with no cell to leave out of the training scDblFinder leaves out every cell
        if (nrow(d2) == 0) stop(NO_TRAINING_SET)
        train(d2, ...)
    }, error = function(e) {
        training_error <<- conditionMessage(e)
        stop(e)
    })
    trainings <<- trainings + 1L
    result
}, "scDblFinder")

call_doublets <- function(cells, known, rate) {
    backend <- if (threads > 1) MulticoreParam(threads, RNGseed = seed) else SerialParam(RNGseed = seed)
    set.seed(seed)
    result <- scDblFinder(
        SingleCellExperiment(list(counts = cells)),
        # scDblFinder fails on a vector of known doublets that names none
        knownDoublets = if (any(known)) known else NULL, knownUse = known_use,
        # given as dbr: the threshold of scDblFinder 1.24 does not look at dbr.per1k
        dbr = rate, dbr.sd = dbr_sd, BPPARAM = backend, verbose = FALSE
    )
    list(
        score = result[["scDblFinder.score"]], call = as.character(result[["scDblFinder.class"]]),
        threshold = unname(metadata(result)[["scDblFinder.threshold"]])
    )
}

counts   <- read_counts(filtered_file)
barcodes <- colnames(counts)
counted  <- colSums(counts) > 0
cells    <- counts[, counted, drop = FALSE]
warnings <- character(0)
skip_reason <- NA_character_
message  <- NA_character_
result   <- NULL
known_summary <- NULL
known    <- rep(FALSE, ncol(cells))
if (known_file != "") {
    given <- read_known(known_file)
    known <- colnames(cells) %in% given
    known_summary <- list(given = length(given), used = sum(known), use = known_use)
}
rate <- if (is.null(dbr)) min(1, dbr_per1k * ncol(cells) / 1000) else dbr

if (ncol(counts) == 0) {
    skip_reason <- "no_called_cells"
    warnings    <- "no_called_cells"
} else {
    if (!all(counted)) warnings <- c(warnings, "cells_without_counts")
    if (!is.null(known_summary) && known_summary[["used"]] < known_summary[["given"]]) {
        warnings <- c(warnings, "known_doublets_not_in_capture")
    }
    if (sum(!known) < min_cells) {
        skip_reason <- "too_few_called_cells"
        message     <- paste0(
            sum(!known), " called cells with counts", if (any(known)) " that are no known doublets",
            "; --min_cells asks for ", min_cells
        )
    } else {
        # nothing but the estimate itself is caught
        result <- tryCatch(call_doublets(cells, known, rate), error = estimate_error)
        if (inherits(result, "error")) {
            message <- conditionMessage(result)
        } else if (trainings == 0L) {
            # the only excused reason is an empty training set
            if (is.null(training_error)) {
                input_error("scDblFinder trained no classifier and gave no reason; its scores are provisional and not used")
            }
            if (training_error != NO_TRAINING_SET) {
                input_error("the classifier of scDblFinder could not be trained: ", training_error)
            }
            message <- training_error
        } else if (any(!is.finite(result[["score"]])) || anyNA(result[["call"]])) {
            message <- "scDblFinder gave scores that are not finite"
        }
        if (!is.na(message)) {
            skip_reason <- "scdblfinder_failed"
            result      <- NULL
        }
    }
    if (!is.na(skip_reason)) {
        warnings <- c(warnings, if (skip_reason == "too_few_called_cells") "too_few_called_cells:scdblfinder" else skip_reason)
    }
}

# ---------------------------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------------------------
score <- rep(NA_real_, length(barcodes))
call  <- rep(NA_character_, length(barcodes))
if (!is.null(result)) {
    score[counted] <- result[["score"]]
    call[counted]  <- result[["call"]]
}
doublets <- sum(call == "doublet", na.rm = TRUE)
if (doublets > ncol(cells) / 2) warnings <- c(warnings, "most_cells_called:scdblfinder")
if (!is.null(known_summary)) {
    known_summary[["called_doublet"]] <- if (is.null(result)) NA else sum(result[["call"]][known] == "doublet")
}
lines <- paste(
    barcodes, ifelse(is.na(score), "", formatC(score, digits = 15, format = "g", width = 1)), ifelse(is.na(call), "", call),
    sep = TAB
)
writeLines(
    c(paste("barcode", "scdblfinder_score", "scdblfinder_call", sep = TAB), if (length(barcodes) > 0) lines),
    paste0(prefix, ".scdblfinder.tsv")
)

caller <- list(
    skipped = !is.na(skip_reason), skip_reason = skip_reason, message = message,
    settings = list(
        dbr_per1k = if (is.null(dbr)) dbr_per1k else NA, dbr = dbr, dbr_sd = dbr_sd, known_use = known_use,
        min_cells = min_cells, threads = threads
    ),
    expected_rate = if (ncol(cells) > 0) round(rate, 6) else NA,
    threshold = if (is.null(result)) NA else round(result[["threshold"]], 6),
    doublets = if (is.null(result)) NA else doublets,
    doublet_rate = if (is.null(result)) NA else round(doublets / ncol(cells), 6),
    cells_not_scored = sum(is.na(call))
)
summary <- list(
    capture_id = capture, skipped = !is.na(skip_reason), skip_reason = skip_reason, seed = seed,
    cells = ncol(counts), genes = nrow(counts), known_doublets = known_summary,
    callers = list(scdblfinder = caller), warnings = as.list(warnings)
)
writeLines(
    toJSON(summary, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = 2),
    paste0(prefix, ".scdblfinder_summary.json")
)
for (code in warnings) cat("SC_SCDBLFINDER WARNING: capture ", capture, ": ", code, NL, sep = "", file = stderr())

version_of <- function(package) as.character(packageVersion(package))
writeLines(c(
    paste0('"', process_name, '":'),
    paste0("    r-base: ", R.version[["major"]], ".", R.version[["minor"]]),
    paste0("    bioconductor-scdblfinder: ", version_of("scDblFinder")),
    paste0("    r-xgboost: ", version_of("xgboost")),
    paste0("    bioconductor-anndatar: ", version_of("anndataR"))
), "versions.yml")
