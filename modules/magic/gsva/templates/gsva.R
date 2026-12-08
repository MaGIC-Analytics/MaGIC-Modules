#!/usr/bin/env Rscript

# GSVA (magic): VST matrix and sample metadata to one bundle directory <prefix>.gsva/ with
# sample-level gene-set scores (GSVA or ssGSEA, GSVA 2.x parameter-object API) per gene-set
# database (PLAN.md 6.7, 6.8, 7.5, 14.7, 14.8; task 06 brief sections 4 and 5 item 5). Gene sets
# come from the bundled MSigDB table of the magic-r-enrich image, a staged gene-set directory,
# and/or GMT files; nothing is downloaded.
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
    library(data.table)
})

TAB    <- intToUtf8(9L)
NL     <- intToUtf8(10L)
DOLLAR <- intToUtf8(36L)

# ---------------------------------------------------------------------------------------------
# Values from Nextflow
# ---------------------------------------------------------------------------------------------
nf_text <- function(x) if (is.null(x) || length(x) == 0 || x %in% c("", "null", "[]")) "" else x

prefix <- nf_text("${task.ext.prefix}")
if (prefix == "") prefix <- "${meta.id}"
analysis_id     <- "${meta.id}"
process_name    <- "${task.process}"
vst_file        <- nf_text("${vst}")
metadata_file   <- nf_text("${sample_metadata}")
geneset_db_dir  <- nf_text("${geneset_db}")
extra_gmt_text  <- nf_text("${extra_gmt}")
cpus            <- suppressWarnings(as.integer(nf_text("${task.cpus}")))
args_text       <- nf_text(r"---(${task.ext.args})---")
if (is.na(cpus) || cpus < 1L) cpus <- 1L

# ---------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------
input_error <- function(...) {
    cat("GSVA error: ", ..., NL, sep = "", file = stderr())
    quit(save = "no", status = 1)
}
log_out <- function(...) cat("[gsva] ", ..., NL, sep = "")

full_match <- function(pattern, x) grepl(paste0("^(?:", pattern, ")", DOLLAR), x, perl = TRUE)
DB_KEY_PATTERN <- "[a-z0-9_]{1,64}"
c_sort  <- function(x) sort(x, method = "radix")
c_order <- function(...) order(..., method = "radix", na.last = TRUE)
strip_version <- function(x) sub(paste0("[.][0-9]+", DOLLAR), "", x)
sig6 <- function(x) signif(x, 6)

# ---------------------------------------------------------------------------------------------
# Options (ext.args): --key value pairs
# ---------------------------------------------------------------------------------------------
tokens <- if (args_text == "") character(0) else strsplit(trimws(args_text), "[[:space:]]+")[[1]]
option_list <- list(
    make_option("--species",     type = "character", default = NA_character_),
    make_option("--dbs",         type = "character", default = NA_character_),
    make_option("--method",      type = "character", default = "gsva"),
    make_option("--min_size",    type = "character", default = "10"),
    make_option("--max_size",    type = "character", default = "500"),
    make_option("--gmt_id_type", type = "character", default = "symbol")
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

species <- opt[["species"]]
if (is.na(species)) input_error("--species is required (human, mouse or other)")
if (!species %in% c("human", "mouse", "other")) input_error("--species must be human, mouse or other; got '", species, "'")
method <- opt[["method"]]
if (!method %in% c("gsva", "ssgsea")) input_error("--method must be gsva or ssgsea; got '", method, "'")
gmt_id_type <- opt[["gmt_id_type"]]
if (!gmt_id_type %in% c("symbol", "ensembl")) input_error("--gmt_id_type must be symbol or ensembl; got '", gmt_id_type, "'")
min_size <- parse_integer("min_size", 1L)
max_size <- parse_integer("max_size", 1L)
if (max_size < min_size) input_error("--max_size (", max_size, ") must be >= --min_size (", min_size, ")")
dbs_text <- opt[["dbs"]]
requested_dbs <- NULL
if (!is.na(dbs_text)) {
    requested_dbs <- strsplit(dbs_text, ",", fixed = TRUE)[[1]]
    if (length(requested_dbs) == 0 || endsWith(dbs_text, ",") || !all(full_match(DB_KEY_PATTERN, requested_dbs))) {
        input_error("--dbs must be a comma list of database keys matching ^", DB_KEY_PATTERN, DOLLAR, "; got '", dbs_text, "'")
    }
    requested_dbs <- unique(requested_dbs)
}
kcdf <- if (method == "gsva") "Gaussian" else NA_character_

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
if (nrow(vst_df) == 0) input_error("the VST matrix has no rows")
if (anyDuplicated(vst_df[["gene_id"]])) input_error("the VST matrix has duplicated gene_id values")
expr <- suppressWarnings(vapply(samples, function(s) as.numeric(vst_df[[s]]), numeric(nrow(vst_df))))
expr <- matrix(expr, nrow = nrow(vst_df), dimnames = list(vst_df[["gene_id"]], samples))
if (any(!is.finite(expr))) input_error("the VST matrix holds missing or non-numeric values")

metadata <- read_tsv_chr(metadata_file, "sample metadata")
if (!"sample" %in% names(metadata)) input_error("the sample metadata has no 'sample' column")
if (anyDuplicated(metadata[["sample"]])) input_error("the sample metadata has duplicated sample IDs")
if (!setequal(metadata[["sample"]], samples)) {
    input_error("the sample metadata and the VST matrix name different samples (only in metadata: ",
                paste(setdiff(metadata[["sample"]], samples), collapse = ", "), "; only in the matrix: ",
                paste(setdiff(samples, metadata[["sample"]]), collapse = ", "), ")")
}
metadata <- metadata[match(samples, metadata[["sample"]]), , drop = FALSE]
n_genes <- nrow(vst_df)

# ---------------------------------------------------------------------------------------------
# Gene sets: table (bundled or staged) and GMT files
# ---------------------------------------------------------------------------------------------
data_dir <- Sys.getenv("MAGIC_DATA_DIR", "/opt/magic/data")
if (data_dir == "") data_dir <- "/opt/magic/data"

geneset_source <- if (geneset_db_dir != "") "custom" else if (species %in% c("human", "mouse")) "bundled" else "none"
msigdb_release <- NA_character_
genesets <- NULL
if (geneset_source != "none") {
    table_file <- if (geneset_source == "custom") file.path(geneset_db_dir, "genesets.tsv.gz") else file.path(data_dir, "msigdb", species, "genesets.tsv.gz")
    where <- if (geneset_source == "custom") paste0("the geneset_db directory '", basename(geneset_db_dir), "'") else paste0("the bundled gene-set directory ", dirname(table_file))
    if (!file.exists(table_file)) input_error(where, " lacks genesets.tsv.gz")
    if (geneset_source == "bundled") {
        manifest_file <- file.path(data_dir, "msigdb", "MANIFEST.json")
        if (!file.exists(manifest_file)) input_error("the bundled MSigDB manifest ", manifest_file, " is missing from the image")
        msigdb_release <- as.character(jsonlite::fromJSON(manifest_file)[["msigdb_release"]])
    }
    genesets <- data.table::fread(cmd = paste("gzip -dc", shQuote(table_file)), sep = TAB, quote = "",
                                  colClasses = "character", na.strings = NULL, showProgress = FALSE)
    miss <- setdiff(c("db_key", "collection", "subcollection", "gs_name", "ensembl_gene", "gene_symbol"), names(genesets))
    if (length(miss) > 0) input_error("genesets.tsv.gz in ", where, " lacks the column(s) ", paste(miss, collapse = ", "))
    genesets <- genesets[, c("db_key", "gs_name", "ensembl_gene", "gene_symbol"), with = FALSE]
    bad_keys <- c_sort(unique(genesets[["db_key"]][!full_match(DB_KEY_PATTERN, genesets[["db_key"]])]))
    if (length(bad_keys) > 0) {
        input_error("invalid db_key value(s) in genesets.tsv.gz: ", paste0("'", bad_keys, "'", collapse = ", "),
                    " (a db_key must match ^", DB_KEY_PATTERN, DOLLAR, ")")
    }
    log_out("gene-set table (", geneset_source, "): ", nrow(genesets), " rows, keys ", paste(c_sort(unique(genesets[["db_key"]])), collapse = ","))
}

gmt_files <- if (extra_gmt_text == "") character(0) else strsplit(extra_gmt_text, " ", fixed = TRUE)[[1]]
gmt_files <- gmt_files[gmt_files != ""]
gmt_sets <- list()
n_gmt_dropped <- 0L
for (f in gmt_files) {
    lines <- tryCatch(readLines(f, warn = FALSE), error = function(e) input_error("cannot read the GMT file '", basename(f), "': ", conditionMessage(e)))
    for (line in lines) {
        if (trimws(line) == "") next
        fields <- strsplit(line, TAB, fixed = TRUE)[[1]]
        name <- trimws(fields[1])
        if (name == "") input_error("the GMT file '", basename(f), "' has a set without a name")
        members <- unique(trimws(fields[-c(1, 2)]))
        members <- members[!is.na(members) & members != ""]
        if (name %in% names(gmt_sets)) { n_gmt_dropped <- n_gmt_dropped + 1L; next }
        gmt_sets[[name]] <- members
    }
}
has_gmt <- length(gmt_files) > 0
if (has_gmt && !is.null(genesets) && "custom" %in% genesets[["db_key"]]) {
    input_error("the gene-set table has the db_key 'custom', which is reserved for the GMT sets when GMT files are given")
}

warnings_out <- character(0)
if (n_gmt_dropped > 0) {
    warnings_out <- c(warnings_out, paste0("gmt_duplicate_set_names:", n_gmt_dropped))
    log_out(n_gmt_dropped, " GMT set(s) repeat an earlier set name and were dropped (the first set of each name is kept)")
}

# ---------------------------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------------------------
bundle <- paste0(prefix, ".gsva")
dir.create(bundle, showWarnings = FALSE)
table_path <- function(name) file.path(bundle, "tables", paste0(prefix, ".", name))
plot_base  <- function(name) file.path(bundle, "plots", paste0(prefix, ".", name))
write_tsv <- function(df, path) {
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    utils::write.table(df, path, sep = TAB, quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA", eol = NL)
}
artifacts <- list()
add_artifact <- function(kind, path, type, format, title, caption, db_key = NA_character_) {
    id <- paste0("gsva.", kind)
    if (!is.na(db_key)) id <- paste0(id, ".", db_key)
    if (type == "plot") id <- paste0(id, ".", format)
    artifacts[[length(artifacts) + 1]] <<- list(
        id = id, type = type, format = format, path = substring(path, nchar(bundle) + 2L),
        section = "gsva", kind = kind, contrast_id = NA_character_, title = title, caption = caption)
}

write_versions <- function() {
    lines <- c(
        paste0('"', process_name, '":'),
        paste0("    r-base: ", paste(R.version[["major"]], R.version[["minor"]], sep = ".")),
        paste0("    bioconductor-gsva: ", as.character(utils::packageVersion("GSVA")))
    )
    if (geneset_source == "bundled") lines <- c(lines, paste0('    msigdb-data: "', msigdb_release, '"'))
    writeLines(lines, "versions.yml")
}
finish <- function(status, status_reason, mapped_fraction) {
    manifest <- list(
        schema_version = "1.0",
        module = "gsva",
        analysis_id = analysis_id,
        status = status,
        status_reason = status_reason,
        params = list(
            species = species,
            dbs = dbs_text,
            method = method,
            kcdf = kcdf,
            min_size = min_size,
            max_size = max_size,
            gmt_id_type = gmt_id_type,
            geneset_source = geneset_source,
            msigdb_release = msigdb_release
        ),
        artifacts = artifacts,
        metrics = list(n_samples = length(samples), n_genes = n_genes, mapped_fraction = mapped_fraction),
        warnings = I(as.character(warnings_out))
    )
    json <- jsonlite::toJSON(manifest, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = TRUE)
    writeLines(json, file.path(bundle, "manifest.json"))
    write_versions()
    log_out("status ", status, if (!is.na(status_reason)) paste0(" (", status_reason, ")") else "")
    quit(save = "no", status = 0)
}

if (is.null(genesets) && !has_gmt) {
    log_out("--species other with no geneset_db and no GMT file: no gene sets to score")
    finish("skipped", "no_reference_data", NA_real_)
}

# ---------------------------------------------------------------------------------------------
# Gene identifier join (PLAN.md 6.8, 14.8 item 1) and duplicates (row variance)
# ---------------------------------------------------------------------------------------------
gene_id   <- vst_df[["gene_id"]]
gene_name <- vst_df[["gene_name"]]
stripped  <- strip_version(gene_id)

table_key <- rep(NA_character_, length(gene_id))
if (!is.null(genesets)) {
    table_ensembl <- unique(genesets[["ensembl_gene"]])
    by_ensembl <- stripped %in% table_ensembl
    sy <- unique(genesets[genesets[["gene_symbol"]] != "", c("gene_symbol", "ensembl_gene"), with = FALSE])
    sy <- sy[c_order(sy[["gene_symbol"]], sy[["ensembl_gene"]])]
    sy <- sy[!duplicated(sy[["gene_symbol"]])]
    ensembl_of_symbol <- setNames(sy[["ensembl_gene"]], sy[["gene_symbol"]])
    by_symbol <- !by_ensembl & gene_name %in% names(ensembl_of_symbol)
    table_key[by_ensembl] <- stripped[by_ensembl]
    table_key[by_symbol] <- unname(ensembl_of_symbol[gene_name[by_symbol]])
}
gmt_members <- unique(unlist(gmt_sets, use.names = FALSE))
gmt_match <- rep(FALSE, length(gene_id))
if (length(gmt_members) > 0) {
    gmt_match <- if (gmt_id_type == "ensembl") stripped %in% strip_version(gmt_members) else gene_name %in% gmt_members
}
mapped <- !is.na(table_key) | gmt_match
mapped_fraction <- mean(mapped)
log_out(sum(mapped), " of ", length(gene_id), " matrix genes map to the gene sets (", signif(mapped_fraction, 4), ")")

gmt_key <- if (gmt_id_type == "ensembl") paste0("gmt:", stripped) else paste0("gmt:", gene_name)
dedup_key <- ifelse(!is.na(table_key), table_key, ifelse(gmt_match, gmt_key, paste0("row:", gene_id)))
row_var <- apply(expr, 1, stats::var)
o <- c_order(dedup_key, -row_var, gene_id)
keep <- sort(o[!duplicated(dedup_key[o])])
if (length(keep) < length(gene_id)) {
    log_out(length(gene_id) - length(keep), " duplicate row(s) removed (same gene after mapping; the row with the larger variance is kept): ",
            paste(c_sort(gene_id[-keep]), collapse = ", "))
}
expr_kept <- expr[keep, , drop = FALSE]
kept_id <- gene_id[keep]; kept_name <- gene_name[keep]; kept_stripped <- stripped[keep]; kept_key <- table_key[keep]

# sets of one database as named lists of matrix row names (gene_id)
table_sets <- function(key) {
    sub <- genesets[genesets[["db_key"]] == key, c("gs_name", "ensembl_gene"), with = FALSE]
    available <- length(unique(sub[["gs_name"]]))
    rows <- data.table::data.table(gene_id = kept_id[!is.na(kept_key)], ensembl_gene = kept_key[!is.na(kept_key)])
    joined <- merge(unique(sub), rows, by = "ensembl_gene", allow.cartesian = TRUE)
    sets <- if (nrow(joined) == 0) list() else split(joined[["gene_id"]], joined[["gs_name"]])
    list(sets = lapply(sets, function(x) unique(x)), available = available)
}
custom_sets <- function() {
    sets <- lapply(gmt_sets, function(members) {
        hit <- if (gmt_id_type == "ensembl") kept_stripped %in% strip_version(members) else kept_name %in% members
        kept_id[hit]
    })
    list(sets = sets[lengths(sets) > 0], available = length(gmt_sets))
}

# ---------------------------------------------------------------------------------------------
# Scoring
# ---------------------------------------------------------------------------------------------
table_keys <- if (is.null(genesets)) character(0) else c_sort(unique(genesets[["db_key"]]))
to_score <- if (is.null(requested_dbs)) table_keys else requested_dbs
if (has_gmt && !"custom" %in% to_score) to_score <- c(to_score, "custom")

bpparam <- if (cpus > 1L) BiocParallel::MulticoreParam(workers = cpus) else BiocParallel::SerialParam()
suppressPackageStartupMessages(library(GSVA))
run_gsva <- function(sets) {
    param <- if (method == "gsva") {
        GSVA::gsvaParam(expr_kept, sets, minSize = min_size, maxSize = max_size, kcdf = "Gaussian", verbose = FALSE)
    } else {
        GSVA::ssgseaParam(expr_kept, sets, minSize = min_size, maxSize = max_size, verbose = FALSE)
    }
    tryCatch(GSVA::gsva(param, verbose = FALSE, BPPARAM = bpparam),
             error = function(e) if (grepl("No gene set left", conditionMessage(e), fixed = TRUE)) NULL else stop(e))
}

annotation_columns <- function() {
    cols <- setdiff(names(metadata), "sample")
    cols <- cols[vapply(cols, function(cl) { n <- length(unique(metadata[[cl]])); n >= 2 && n <= 8 }, logical(1))]
    if ("condition" %in% cols) cols <- c("condition", setdiff(cols, "condition"))
    head(cols, 4)
}
ANNOTATION_PALETTES <- c("Dark 3", "Set 2", "Warm", "Cold")
save_heatmap <- function(scores, key) {
    suppressPackageStartupMessages(library(ComplexHeatmap))
    v <- apply(scores, 1, stats::var)
    top <- scores[c_order(-v, rownames(scores))[seq_len(min(50L, nrow(scores)))], , drop = FALSE]
    z <- t(scale(t(top)))
    z[!is.finite(z)] <- 0
    ann <- annotation_columns()
    top_annotation <- NULL
    if (length(ann) > 0) {
        df <- data.frame(metadata[, ann, drop = FALSE], check.names = FALSE)
        colours <- setNames(lapply(seq_along(ann), function(i) {
            lv <- c_sort(unique(df[[ann[i]]]))
            setNames(grDevices::hcl.colors(max(length(lv), 2L), ANNOTATION_PALETTES[i])[seq_along(lv)], lv)
        }), ann)
        top_annotation <- ComplexHeatmap::HeatmapAnnotation(df = df, col = colours, annotation_name_side = "left")
    }
    ht <- ComplexHeatmap::Heatmap(
        z, name = "row z-score",
        col = circlize::colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B")),
        top_annotation = top_annotation, cluster_columns = FALSE, cluster_rows = nrow(z) > 1,
        row_names_gp = grid::gpar(fontsize = 7), column_names_gp = grid::gpar(fontsize = 8),
        column_title = paste0(if (method == "gsva") "GSVA" else "ssGSEA", " scores (", key, "), ", nrow(z), " most variable sets"))
    width  <- 6.5 + 0.35 * ncol(z) + 0.075 * max(nchar(rownames(z)))
    height <- 2.5 + 0.14 * nrow(z) + 0.3 * length(ann)
    base <- plot_base(paste0(key, ".gsva_heatmap"))
    dir.create(dirname(base), showWarnings = FALSE, recursive = TRUE)
    set.seed(1)
    ragg::agg_png(paste0(base, ".png"), width = width, height = height, units = "in", res = 150)
    ComplexHeatmap::draw(ht, merge_legends = TRUE, padding = grid::unit(c(2, 18, 2, 2), "mm"))
    invisible(grDevices::dev.off())
    grDevices::pdf(paste0(base, ".pdf"), width = width, height = height, useDingbats = FALSE)
    ComplexHeatmap::draw(ht, merge_legends = TRUE, padding = grid::unit(c(2, 18, 2, 2), "mm"))
    invisible(grDevices::dev.off())
    base
}

method_text <- if (method == "gsva") "GSVA (kcdf Gaussian)" else "ssGSEA"
summary_rows <- list()
score_artifacts <- list()
heatmap_list <- list()
for (key in to_score) {
    if (key == "custom" && has_gmt) {
        db <- custom_sets()
    } else if (key %in% table_keys) {
        db <- table_sets(key)
    } else {
        warnings_out <- c(warnings_out, paste0("db_not_found:", key))
        log_out("requested database '", key, "' is not in the gene-set table")
        summary_rows[[length(summary_rows) + 1]] <- data.frame(db_key = key, n_sets_available = 0L, n_sets_scored = 0L, status = "db_not_found")
        next
    }
    sizes <- lengths(db[["sets"]])
    sets <- db[["sets"]][sizes >= min_size & sizes <= max_size]
    scores <- if (length(sets) > 0) run_gsva(sets) else NULL
    if (is.null(scores) || nrow(scores) == 0) {
        log_out(key, ": no set has between ", min_size, " and ", max_size, " genes in the matrix")
        summary_rows[[length(summary_rows) + 1]] <- data.frame(db_key = key, n_sets_available = db[["available"]], n_sets_scored = 0L, status = "no_sets_tested")
        next
    }
    scores <- as.matrix(scores)[, samples, drop = FALSE]
    scores <- scores[c_order(rownames(scores)), , drop = FALSE]
    log_out(key, ": ", nrow(scores), " of ", db[["available"]], " sets scored")
    out <- data.frame(gs_name = rownames(scores), check.names = FALSE)
    out <- cbind(out, as.data.frame(sig6(scores), check.names = FALSE))
    path <- table_path(paste0(key, ".gsva_scores.tsv"))
    write_tsv(out, path)
    score_artifacts[[length(score_artifacts) + 1]] <- list(key = key, path = path)
    summary_rows[[length(summary_rows) + 1]] <- data.frame(db_key = key, n_sets_available = db[["available"]], n_sets_scored = nrow(scores), status = "ok")
    if (nrow(scores) < 2) {
        warnings_out <- c(warnings_out, paste0("heatmap_skipped:", key))
        log_out(key, ": fewer than two sets scored, no heatmap")
    } else {
        heatmap_list[[length(heatmap_list) + 1]] <- list(key = key, base = save_heatmap(scores, key), n = min(50L, nrow(scores)))
    }
}

for (a in score_artifacts) {
    add_artifact("gsva_table", a[["path"]], "table", "tsv", paste0(if (method == "gsva") "GSVA" else "ssGSEA", " scores (", a[["key"]], ")"),
                 paste0(method_text, " enrichment scores per sample on the VST matrix, one row per gene set of ", a[["key"]],
                        " with ", min_size, " to ", max_size, " genes in the matrix."), db_key = a[["key"]])
}
summary_table <- do.call(rbind, summary_rows)
summary_path <- table_path("gsva_summary.tsv")
write_tsv(summary_table, summary_path)
add_artifact("gsva_summary_table", summary_path, "table", "tsv", "GSVA summary",
             "Gene-set databases scored: sets available, sets scored (size bounds applied) and status per database.")
for (h in heatmap_list) {
    caption <- paste0("Row-scaled ", method_text, " scores of the ", h[["n"]], " most variable gene sets of ", h[["key"]],
                      "; columns are samples, annotated with metadata columns.")
    title <- paste0(if (method == "gsva") "GSVA" else "ssGSEA", " heatmap (", h[["key"]], ")")
    add_artifact("gsva_heatmap", paste0(h[["base"]], ".png"), "plot", "png", title, caption, db_key = h[["key"]])
    add_artifact("gsva_heatmap", paste0(h[["base"]], ".pdf"), "plot", "pdf", title, caption, db_key = h[["key"]])
}

if (any(summary_table[["status"]] == "ok")) {
    finish("ok", NA_character_, mapped_fraction)
} else if (mapped_fraction == 0) {
    finish("empty", "no_mapped_genes", mapped_fraction)
} else {
    finish("empty", "no_sets_tested", mapped_fraction)
}
