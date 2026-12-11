#!/usr/bin/env Rscript

# PATHWAY (magic): per-contrast DESeq2 result tables to one bundle directory <prefix>.pathway/
# with GSEA (fgsea) and ORA (clusterProfiler::enricher) results on the gene-set tables bundled in
# magic-r-enrich, on a custom gene-set directory, and on extra GMT files (PLAN.md 6.7, 6.8, 7.4,
# 14.7, 14.8, 14.10, 14.11, 14.17 items 5 and 6; task 05 brief sections 4 and 5; task 12c brief
# sections 1.3 and 1.4). Runs offline: it reads only staged inputs and the bundled data; it loads
# no gene-set download package and no organism or KEGG function.
#
# Layout: one folder per database key, <db>/tables/ and <db>/plots/; every file name carries
# <prefix>.<contrast_id>.<db>. Database keys match [a-z0-9_]{1,64} (table keys are checked, the
# GMT key is 'custom'), so a key is always a safe folder name and never '.', '..' or manifest.json.
# A database with no GSEA or ORA row in any contrast has no folder. DEG rule (all modules):
# padj < alpha, log2FoldChange neither NA nor 0, |log2FoldChange| >= lfc_threshold; up = DEG with
# log2FoldChange > 0, down = DEG with < 0, all = up and down together.
#
# Nextflow renders this file as a template before R runs it: this script therefore uses no
# dollar sign and no backslash of its own. Tab, newline, carriage return and the regex end
# anchor come from intToUtf8().

invisible(Sys.setlocale("LC_COLLATE", "C"))
set.seed(1)
options(warn = 1, stringsAsFactors = FALSE, mc.cores = 1L)

TAB    <- intToUtf8(9L)
NL     <- intToUtf8(10L)
CR     <- intToUtf8(13L)
DOLLAR <- intToUtf8(36L)

# ---------------------------------------------------------------------------------------------
# Values from Nextflow
# ---------------------------------------------------------------------------------------------
nf_text <- function(x) if (is.null(x) || length(x) == 0 || x %in% c("", "null", "[]")) "" else x

prefix <- nf_text("${task.ext.prefix}")
if (prefix == "") prefix <- "${meta.id}"
analysis_id    <- "${meta.id}"
process_name   <- "${task.process}"
results_text   <- nf_text("${results}")
geneset_db_dir <- nf_text("${geneset_db}")
gmt_text       <- nf_text("${extra_gmt}")
args_text      <- nf_text(r"---(${task.ext.args})---")

# ---------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------
input_error <- function(...) {
    cat("PATHWAY input error: ", ..., NL, sep = "", file = stderr())
    quit(save = "no", status = 1)
}
fail <- function(...) {
    cat("PATHWAY error: ", ..., NL, sep = "", file = stderr())
    quit(save = "no", status = 1)
}
log_err  <- function(...) cat("[pathway] ", ..., NL, sep = "", file = stderr())
announce <- function(code, message) cat("PATHWAY WARNING: ", code, " - ", message, NL, sep = "", file = stderr())

full_match <- function(pattern, x) grepl(paste0("^(?:", pattern, ")", DOLLAR), x, perl = TRUE)
ID_PATTERN     <- "[A-Za-z0-9_.-]{1,64}"
DB_KEY_PATTERN <- "[a-z0-9_]{1,64}"
c_sort  <- function(x) sort(x, method = "radix")                       # byte (C-locale) order
c_order <- function(...) order(..., method = "radix", na.last = TRUE)
quote_list <- function(x) paste(x, collapse = ", ")
strip_version <- function(x) sub(paste0("[.][0-9]+", DOLLAR), "", x)  # trailing dot and digits

# Warnings and messages of fgsea, clusterProfiler and ggplot2 go to the task log, never fail the task
quietly <- function(expr, what) {
    withCallingHandlers(expr,
        warning = function(w) {
            cat("[pathway] note from ", what, ": ", conditionMessage(w), NL, sep = "", file = stderr())
            invokeRestart("muffleWarning")
        },
        message = function(m) {
            cat("[pathway] message from ", what, ": ", conditionMessage(m), sep = "", file = stderr())
            invokeRestart("muffleMessage")
        })
}

# ---------------------------------------------------------------------------------------------
# Options (ext.args): --key value pairs only (task 05 brief 4.2)
# ---------------------------------------------------------------------------------------------
KNOWN_OPTIONS <- c("species", "dbs", "rank", "alpha", "lfc_threshold", "min_size", "max_size", "top_n", "ora_min_degs", "gmt_id_type")
tokens <- if (args_text == "") character(0) else strsplit(trimws(args_text), "[[:space:]]+")[[1]]
opt <- list()
i <- 1L
while (i <= length(tokens)) {
    token <- tokens[i]
    if (!startsWith(token, "--")) input_error("unexpected value '", token, "' in ext.args (options are --key value pairs)")
    key <- substring(token, 3L)
    if (!key %in% KNOWN_OPTIONS) input_error("unknown option '", token, "' (known options: ", paste0("--", KNOWN_OPTIONS, collapse = ", "), ")")
    if (!is.null(opt[[key]])) input_error("option --", key, " is given more than once")
    if (i == length(tokens) || startsWith(tokens[i + 1L], "--")) input_error("option --", key, " needs a value")
    opt[[key]] <- tokens[i + 1L]
    i <- i + 2L
}
option_or <- function(name, default) if (is.null(opt[[name]])) default else opt[[name]]

NUMBER_PATTERN  <- "[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?"
INTEGER_PATTERN <- "[0-9]+"
parse_number <- function(name, default, lower, lower_inclusive, upper = Inf) {
    text <- option_or(name, default)
    value <- if (full_match(NUMBER_PATTERN, text)) as.numeric(text) else NA_real_
    ok <- !is.na(value) && is.finite(value) && value <= upper && (if (lower_inclusive) value >= lower else value > lower)
    if (!ok) input_error("--", name, " must be a number ", if (lower_inclusive) ">= " else "> ", lower,
                         if (is.finite(upper)) paste0(" and <= ", upper) else "", "; got '", text, "'")
    value
}
parse_integer <- function(name, default, lower) {
    text <- option_or(name, default)
    if (!full_match(INTEGER_PATTERN, text) || as.numeric(text) < lower || as.numeric(text) > .Machine[["integer.max"]]) {
        input_error("--", name, " must be an integer >= ", lower, "; got '", text, "'")
    }
    as.integer(text)
}
parse_choice <- function(name, default, choices) {
    value <- option_or(name, default)
    if (!value %in% choices) input_error("--", name, " must be one of ", quote_list(choices), "; got '", value, "'")
    value
}

if (is.null(opt[["species"]])) input_error("--species is required (human, mouse or other), also when a gene-set directory is staged")
species       <- parse_choice("species", NA, c("human", "mouse", "other"))
rank_by       <- parse_choice("rank", "stat", c("stat", "shrunken_lfc"))
gmt_id_type   <- parse_choice("gmt_id_type", "symbol", c("symbol", "ensembl"))
alpha         <- parse_number("alpha", "0.05", 0, FALSE, 1)
lfc_threshold <- parse_number("lfc_threshold", "0", 0, TRUE)
min_size      <- parse_integer("min_size", "10", 1L)
max_size      <- parse_integer("max_size", "500", 1L)
top_n         <- parse_integer("top_n", "20", 1L)
ora_min_degs  <- parse_integer("ora_min_degs", "25", 0L)   # PLAN.md 14.14 item 2; 0 disables the rule
if (max_size < min_size) input_error("--max_size (", max_size, ") must be >= --min_size (", min_size, ")")
dbs_raw <- if (is.null(opt[["dbs"]])) NA_character_ else opt[["dbs"]]
dbs_requested <- NULL
if (!is.na(dbs_raw)) {
    dbs_requested <- strsplit(dbs_raw, ",", fixed = TRUE)[[1]]
    if (endsWith(dbs_raw, ",")) dbs_requested <- c(dbs_requested, "")
    bad <- dbs_requested[!full_match(DB_KEY_PATTERN, dbs_requested)]
    if (length(bad) > 0) input_error("--dbs must be a comma list of keys matching ", DB_KEY_PATTERN, "; invalid: '", paste(bad, collapse = "', '"), "'")
    if (anyDuplicated(dbs_requested)) input_error("--dbs lists a key twice: ", quote_list(unique(dbs_requested[duplicated(dbs_requested)])))
}
rank_column <- if (rank_by == "stat") "stat" else "log2FoldChange_shrunk"
rank_words  <- if (rank_by == "stat") "the Wald statistic" else "the shrunken log2 fold change"

# ---------------------------------------------------------------------------------------------
# Gene-set source and output helpers
# ---------------------------------------------------------------------------------------------
data_dir <- Sys.getenv("MAGIC_DATA_DIR")
if (data_dir == "") data_dir <- "/opt/magic/data"
geneset_source <- if (geneset_db_dir != "") "custom" else if (species %in% c("human", "mouse")) "bundled" else "none"
gmt_files <- if (gmt_text == "") character(0) else strsplit(trimws(gmt_text), "[[:space:]]+")[[1]]
has_gmt <- length(gmt_files) > 0

msigdb_release <- NA_character_
if (geneset_source == "bundled") {
    manifest_path <- file.path(data_dir, "msigdb", "MANIFEST.json")
    if (!file.exists(manifest_path)) fail("the bundled gene-set manifest ", manifest_path, " is missing (is this the magic-r-enrich image?)")
    msigdb_release <- jsonlite::fromJSON(manifest_path)[["msigdb_release"]]
    if (!is.character(msigdb_release) || length(msigdb_release) != 1 || !nzchar(msigdb_release)) {
        fail("the bundled gene-set manifest has no msigdb_release string")
    }
}

bundle <- paste0(prefix, ".pathway")
dir.create(bundle, showWarnings = FALSE)
# <bundle>/<db>/tables or <bundle>/<db>/plots, created when the first file is written there
db_dir <- function(db, sub) {
    d <- file.path(bundle, db, sub)
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    d
}

write_tsv <- function(df, path) {
    utils::write.table(df, path, sep = TAB, quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA", eol = NL)
}

write_versions <- function() {
    v <- function(p) as.character(utils::packageVersion(p))
    writeLines(c(
        paste0('"', process_name, '":'),
        paste0("    r-base: ", paste(R.version[["major"]], R.version[["minor"]], sep = ".")),
        paste0("    bioconductor-fgsea: ", v("fgsea")),
        paste0("    bioconductor-clusterprofiler: ", v("clusterProfiler")),
        paste0("    bioconductor-biocparallel: ", v("BiocParallel")),
        paste0("    r-ggplot2: ", v("ggplot2")),
        paste0("    r-cowplot: ", v("cowplot")),
        paste0("    r-ragg: ", v("ragg")),
        paste0("    r-jsonlite: ", v("jsonlite"))
    ), "versions.yml")
}

artifacts <- list()
add_artifact <- function(kind, path, type, format, title, caption, contrast_id, db = NA_character_) {
    id <- paste0("pathway.", kind, ".", contrast_id)
    if (!is.na(db)) id <- paste0(id, ".", db)
    if (type == "plot") id <- paste0(id, ".", format)
    artifacts[[length(artifacts) + 1L]] <<- list(
        id = id, type = type, format = format, path = substring(path, nchar(bundle) + 2L),
        section = "pathway", kind = kind, contrast_id = contrast_id, title = title, caption = caption)
}

write_manifest <- function(status, status_reason, mapped_fraction, contrast_metrics, warnings) {
    for (a in artifacts) {
        full <- file.path(bundle, a[["path"]])
        if (!file.exists(full) || file.size(full) == 0) fail("artifact file ", a[["path"]], " is missing or empty")
    }
    manifest <- list(
        schema_version = "1.0",
        module = "pathway",
        analysis_id = analysis_id,
        status = status,
        status_reason = status_reason,
        params = list(
            species = species,
            dbs = dbs_raw,
            rank = rank_by,
            alpha = alpha,
            lfc_threshold = lfc_threshold,
            min_size = min_size,
            max_size = max_size,
            top_n = top_n,
            ora_min_degs = ora_min_degs,
            gmt_id_type = gmt_id_type,
            geneset_source = geneset_source,
            msigdb_release = msigdb_release
        ),
        artifacts = artifacts,
        metrics = list(
            mapped_fraction = mapped_fraction,
            contrasts = contrast_metrics
        ),
        warnings = I(as.character(warnings))
    )
    json <- jsonlite::toJSON(manifest, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = TRUE)
    writeLines(json, file.path(bundle, "manifest.json"))
}

# ---------------------------------------------------------------------------------------------
# No result table at all (PLAN.md 14.10 item 2): checked after the options, before any gene set
# ---------------------------------------------------------------------------------------------
result_files <- if (results_text == "") character(0) else strsplit(trimws(results_text), "[[:space:]]+")[[1]]
if (length(result_files) == 0) {
    cat("PATHWAY: no contrast table was received; pathway analysis skipped (status skipped, no_contrasts)", NL, sep = "")
    write_manifest("skipped", "no_contrasts", NA_real_, list(), character(0))
    write_versions()
    quit(save = "no", status = 0)
}

# ---------------------------------------------------------------------------------------------
# Contrast IDs from the file names (PLAN.md 14.6 item 7) and the DE tables (PLAN.md 6.5)
# ---------------------------------------------------------------------------------------------
SUFFIX <- ".deseq2.results.tsv"
DE_COLUMNS <- c("gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "log2FoldChange_shrunk")
contrast_of <- function(name) {
    if (!endsWith(name, SUFFIX) || nchar(name) == nchar(SUFFIX)) input_error("result table '", name, "' does not end in ", SUFFIX)
    rest <- substring(name, 1L, nchar(name) - nchar(SUFFIX))
    lead <- paste0(prefix, ".")
    if (startsWith(rest, lead)) rest <- substring(rest, nchar(lead) + 1L)
    if (!full_match(ID_PATTERN, rest)) input_error("result table '", name, "': contrast ID '", rest, "' does not match ", ID_PATTERN)
    rest
}
contrast_ids <- vapply(basename(result_files), contrast_of, character(1), USE.NAMES = FALSE)
if (anyDuplicated(contrast_ids)) {
    dup <- unique(contrast_ids[duplicated(contrast_ids)])
    input_error("contrast ID ", quote_list(dup), " occurs twice (files: ", quote_list(basename(result_files)[contrast_ids %in% dup]), ")")
}
ord <- c_order(contrast_ids)
contrast_ids <- contrast_ids[ord]
result_files <- result_files[ord]

as_number <- function(x, column, file) {
    x[x == ""] <- "NA"
    out <- suppressWarnings(as.numeric(x))
    bad <- is.na(out) & x != "NA" & x != "NaN"
    if (any(bad)) input_error("result table '", file, "': column ", column, " holds a value that is not a number: '", x[which(bad)[1]], "'")
    out
}
read_de <- function(path) {
    name <- basename(path)
    df <- tryCatch(
        utils::read.delim(path, header = TRUE, sep = TAB, quote = "", comment.char = "", colClasses = "character",
                          na.strings = character(0), check.names = FALSE),
        error = function(e) input_error("cannot read the result table '", name, "': ", conditionMessage(e)))
    missing <- setdiff(DE_COLUMNS, names(df))
    if (length(missing) > 0) input_error("result table '", name, "' lacks column(s) ", quote_list(missing))
    if (any(df[["gene_id"]] == "")) input_error("result table '", name, "' has an empty gene_id")
    name_col <- df[["gene_name"]]
    name_col[name_col == "NA"] <- ""
    data.frame(
        gene_id = df[["gene_id"]],
        gene_name = name_col,
        display = ifelse(name_col == "", df[["gene_id"]], name_col),
        sid = strip_version(df[["gene_id"]]),
        lfc = as_number(df[["log2FoldChange"]], "log2FoldChange", name),
        padj = as_number(df[["padj"]], "padj", name),
        score = as_number(df[[rank_column]], rank_column, name),
        check.names = FALSE)
}
de_tables <- setNames(lapply(result_files, read_de), contrast_ids)
for (cid in contrast_ids) log_err("contrast ", cid, ": ", nrow(de_tables[[cid]]), " genes")

# ---------------------------------------------------------------------------------------------
# Gene sets: the table source (bundled or custom) and the GMT source (db_key custom)
# ---------------------------------------------------------------------------------------------
GS_COLUMNS <- c("db_key", "collection", "subcollection", "gs_name", "ensembl_gene", "gene_symbol")
DEFAULT_KEYS <- c("hallmark", "c2", "kegg", "reactome", "go_bp", "go_mf", "go_cc")
has_table <- geneset_source != "none"
warnings_db <- character(0)
gs <- NULL
if (has_table) {
    gs_path <- if (geneset_source == "custom") file.path(geneset_db_dir, "genesets.tsv.gz") else file.path(data_dir, "msigdb", species, "genesets.tsv.gz")
    if (!file.exists(gs_path) || dir.exists(gs_path)) {
        if (geneset_source == "custom") input_error("the gene-set directory '", basename(geneset_db_dir), "' holds no genesets.tsv.gz")
        fail("the bundled gene-set table ", gs_path, " is missing (is this the magic-r-enrich image?)")
    }
    gs <- tryCatch(
        utils::read.delim(gzfile(gs_path), header = TRUE, sep = TAB, quote = "", comment.char = "", colClasses = "character",
                          na.strings = character(0), check.names = FALSE),
        error = function(e) input_error("cannot read the gene-set table: ", conditionMessage(e)))
    if (!identical(names(gs), GS_COLUMNS)) {
        input_error("the gene-set table must have exactly the columns ", quote_list(GS_COLUMNS), "; found ", quote_list(names(gs)))
    }
    bad_keys <- unique(gs[["db_key"]][!full_match(DB_KEY_PATTERN, gs[["db_key"]])])
    if (length(bad_keys) > 0) {
        input_error("the gene-set table has db_key value(s) that do not match ", DB_KEY_PATTERN, ": '", paste(head(bad_keys, 10), collapse = "', '"), "'")
    }
    if (any(gs[["gs_name"]] == "")) input_error("the gene-set table has a row with an empty gs_name")
    if (has_gmt && "custom" %in% gs[["db_key"]]) {
        input_error("the gene-set table already uses the db_key 'custom', which the GMT files would also use")
    }
    log_err("gene-set table (", geneset_source, "): ", nrow(gs), " rows, keys ", quote_list(unique(gs[["db_key"]])))
}
table_keys <- if (has_table) unique(gs[["db_key"]]) else character(0)

# databases to analyse from the table, in order (PLAN.md 14.8 item 4)
if (is.null(dbs_requested)) {
    selected <- c(DEFAULT_KEYS[DEFAULT_KEYS %in% table_keys], c_sort(setdiff(table_keys, DEFAULT_KEYS)))
} else {
    selected <- dbs_requested[dbs_requested %in% table_keys]
    for (key in dbs_requested[!dbs_requested %in% table_keys]) {
        if (key == "custom" && has_gmt) next          # the GMT sets are db_key custom and always analysed
        warnings_db <- c(warnings_db, paste0("db_not_found:", key))
        announce(paste0("db_not_found:", key), paste0("--dbs requests '", key, "', which the ",
                 if (has_table) paste0(geneset_source, " gene-set table does not contain") else "run has no gene-set table for", "; ignored"))
    }
}

# GMT files: db_key custom, joined by --gmt_id_type only
custom_sets <- list()
for (f in gmt_files) {
    lines <- readLines(f, warn = FALSE, encoding = "UTF-8")
    lines <- trimws(sub(paste0(CR, "+", DOLLAR), "", lines))
    for (line in lines[lines != ""]) {
        fields <- trimws(strsplit(line, TAB, fixed = TRUE)[[1]])
        if (length(fields) < 2 || fields[1] == "") input_error("GMT file '", basename(f), "': malformed line (name, description, members, tab-separated): '", substr(line, 1, 80), "'")
        members <- if (length(fields) >= 3) fields[3:length(fields)] else character(0)
        members <- members[members != ""]
        if (gmt_id_type == "ensembl") members <- strip_version(members)
        if (!is.null(custom_sets[[fields[1]]])) input_error("gene set '", fields[1], "' occurs more than once in the GMT files")
        custom_sets[[fields[1]]] <- unique(members)
    }
}
if (has_gmt) log_err("GMT files: ", length(custom_sets), " sets, identifier type ", gmt_id_type)
has_custom <- has_gmt && length(custom_sets) > 0
dbs_analysed <- c(selected, if (has_gmt) "custom")

# ---------------------------------------------------------------------------------------------
# Gene identifier join (PLAN.md 6.8, 14.8 item 1; task 05 brief work item 5)
# ---------------------------------------------------------------------------------------------
all_sids  <- unique(unlist(lapply(de_tables, function(d) d[["sid"]])))
all_names <- unique(unlist(lapply(de_tables, function(d) d[["gene_name"]])))
all_names <- all_names[all_names != ""]

if (has_table) {
    # matching uses every row of the table, before the --dbs filter
    ens_known <- all_sids[all_sids %in% gs[["ensembl_gene"]] & all_sids != ""]
    sym_known <- all_names[all_names %in% gs[["gene_symbol"]]]
    # a symbol-matched gene is keyed by the alphabetically first Ensembl ID the table pairs with it
    sy <- unique(gs[gs[["gene_symbol"]] %in% sym_known, c("gene_symbol", "ensembl_gene")])
    sy[["ens"]] <- ifelse(sy[["ensembl_gene"]] == "", NA_character_, sy[["ensembl_gene"]])
    sy <- sy[c_order(sy[["gene_symbol"]], sy[["ens"]]), , drop = FALSE]
    sy <- sy[!duplicated(sy[["gene_symbol"]]), , drop = FALSE]
    symbol_key <- setNames(ifelse(is.na(sy[["ens"]]), sy[["gene_symbol"]], sy[["ens"]]), sy[["gene_symbol"]])
    # only the rows of the analysed databases that can involve an input gene are kept
    gs <- gs[gs[["db_key"]] %in% selected & (gs[["ensembl_gene"]] %in% ens_known | gs[["gene_symbol"]] %in% sym_known), , drop = FALSE]
    invisible(gc(verbose = FALSE))
}
custom_members <- unique(unlist(custom_sets))

map_table_source <- function(d) {
    by_ens <- d[["sid"]] %in% ens_known
    by_sym <- !by_ens & d[["gene_name"]] %in% sym_known
    d[["how"]] <- ifelse(by_ens, "ensembl", ifelse(by_sym, "symbol", NA_character_))
    d[["key"]] <- ifelse(by_ens, d[["sid"]], ifelse(by_sym, unname(symbol_key[d[["gene_name"]]]), NA_character_))
    d
}
map_custom_source <- function(d) {
    member <- if (gmt_id_type == "symbol") d[["gene_name"]] else d[["sid"]]
    hit <- member != "" & member %in% custom_members
    d[["how"]] <- ifelse(hit, gmt_id_type, NA_character_)
    d[["key"]] <- ifelse(hit, member, NA_character_)
    d
}
# duplicates after mapping keep the largest absolute ranking statistic; NA ranks lowest; ties go
# to the alphabetically first gene_id
keep_one_per_gene <- function(m) {
    m <- m[!is.na(m[["key"]]), , drop = FALSE]
    s <- abs(m[["score"]])
    s[is.na(s)] <- -Inf
    m <- m[order(m[["key"]], -s, m[["gene_id"]], method = "radix"), , drop = FALSE]
    m <- m[!duplicated(m[["key"]]), , drop = FALSE]
    m <- m[c_order(m[["key"]]), , drop = FALSE]
    m[["uid"]] <- sprintf("g%d", seq_len(nrow(m)))      # internal identifier, safe for fgsea and enricher
    rownames(m) <- NULL
    m
}

mapped_ids <- character(0)
kept <- list()          # kept[[cid]][["table" | "custom"]]: one row per gene
for (cid in contrast_ids) {
    d <- de_tables[[cid]]
    kept[[cid]] <- list()
    if (has_table) {
        mt <- map_table_source(d)
        mapped_ids <- c(mapped_ids, mt[["gene_id"]][!is.na(mt[["key"]])])
        kept[[cid]][["table"]] <- keep_one_per_gene(mt)
    }
    if (has_custom) {
        mc <- map_custom_source(d)
        mapped_ids <- c(mapped_ids, mc[["gene_id"]][!is.na(mc[["key"]])])
        kept[[cid]][["custom"]] <- keep_one_per_gene(mc)
    }
}
all_gene_ids <- unique(unlist(lapply(de_tables, function(d) d[["gene_id"]])))
no_reference <- length(selected) == 0 && !has_gmt
mapped_fraction <- if (no_reference) NA_real_ else if (length(all_gene_ids) == 0) 0 else length(unique(mapped_ids)) / length(all_gene_ids)
if (!is.na(mapped_fraction)) log_err("mapped_fraction: ", length(unique(mapped_ids)), " of ", length(all_gene_ids), " distinct gene_id values")

# ---------------------------------------------------------------------------------------------
# No reference data: nothing to analyse (status skipped; no table is written)
# ---------------------------------------------------------------------------------------------
if (no_reference) {
    log_err("no gene-set source to analyse (geneset_source ", geneset_source, ", no GMT file); status skipped / no_reference_data")
    metrics <- lapply(contrast_ids, function(cid) list(contrast_id = cid, top_pathways = list()))
    write_manifest("skipped", "no_reference_data", NA_real_, metrics, warnings_db)
    write_versions()
    quit(save = "no", status = 0)
}

# ---------------------------------------------------------------------------------------------
# Analyses per contrast and database
# ---------------------------------------------------------------------------------------------
suppressPackageStartupMessages(library(ggplot2))
BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)

# gene-set membership in the internal identifiers of one contrast's kept rows (two columns: term, gene)
term2gene <- function(db, m) {
    if (is.null(m) || nrow(m) == 0) return(data.frame(term = character(0), gene = character(0)))
    if (db == "custom") {
        parts <- lapply(names(custom_sets), function(s) {
            hit <- m[["uid"]][m[["key"]] %in% custom_sets[[s]]]
            data.frame(term = rep(s, length(hit)), gene = hit)
        })
        out <- do.call(rbind, c(parts, list(data.frame(term = character(0), gene = character(0)))))
    } else {
        g <- gs[gs[["db_key"]] == db, , drop = FALSE]
        e <- m[m[["how"]] == "ensembl", , drop = FALSE]
        s <- m[m[["how"]] == "symbol", , drop = FALSE]
        a <- g[g[["ensembl_gene"]] %in% e[["sid"]], , drop = FALSE]
        b <- g[g[["gene_symbol"]] %in% s[["gene_name"]], , drop = FALSE]
        out <- rbind(
            data.frame(term = a[["gs_name"]], gene = e[["uid"]][match(a[["ensembl_gene"]], e[["sid"]])]),
            data.frame(term = b[["gs_name"]], gene = s[["uid"]][match(b[["gene_symbol"]], s[["gene_name"]])]))
    }
    out <- unique(out)
    out[c_order(out[["term"]], out[["gene"]]), , drop = FALSE]
}

# ranking: finite statistics only, statistic descending, then gene identifier ascending (fixed tie order)
ranking_of <- function(m) {
    if (is.null(m)) return(NULL)
    r <- m[is.finite(m[["score"]]), , drop = FALSE]
    r <- r[order(-r[["score"]], r[["key"]], method = "radix"), , drop = FALSE]
    setNames(r[["score"]], r[["uid"]])
}

GSEA_COLUMNS <- c("contrast_id", "db", "gs_name", "size", "es", "nes", "pvalue", "padj", "direction", "leading_edge")
ORA_COLUMNS  <- c("contrast_id", "db", "direction", "gs_name", "n_overlap", "n_query", "set_size", "n_universe",
                  "fold_enrichment", "pvalue", "padj", "genes")
empty_gsea <- function() data.frame(contrast_id = character(0), db = character(0), gs_name = character(0), size = integer(0),
                                    es = numeric(0), nes = numeric(0), pvalue = numeric(0), padj = numeric(0),
                                    direction = character(0), leading_edge = character(0))
empty_ora <- function() data.frame(contrast_id = character(0), db = character(0), direction = character(0), gs_name = character(0),
                                   n_overlap = integer(0), n_query = integer(0), set_size = integer(0), n_universe = integer(0),
                                   fold_enrichment = numeric(0), pvalue = numeric(0), padj = numeric(0), genes = character(0))

run_gsea <- function(cid, db, stats, pathways, names_of) {
    if (length(pathways) == 0) return(empty_gsea())
    set.seed(1)
    res <- quietly(fgsea::fgsea(pathways = pathways, stats = stats, minSize = min_size, maxSize = max_size,
                                eps = 0, scoreType = "std", BPPARAM = BiocParallel::SerialParam()), "fgsea")
    if (nrow(res) == 0) return(empty_gsea())
    nes <- res[["NES"]]
    data.frame(
        contrast_id = cid, db = db, gs_name = res[["pathway"]], size = as.integer(res[["size"]]),
        es = res[["ES"]], nes = nes, pvalue = res[["pval"]], padj = res[["padj"]],
        direction = ifelse(is.na(nes), ifelse(res[["ES"]] > 0, "up", "down"), ifelse(nes > 0, "up", "down")),
        leading_edge = vapply(res[["leadingEdge"]], function(le) paste(names_of[le], collapse = ","), character(1)))
}

ratio_part <- function(x, k) as.integer(vapply(strsplit(x, "/", fixed = TRUE), function(p) p[k], character(1)))
run_ora <- function(cid, db, direction, query, universe, t2g, names_of) {
    if (length(query) == 0 || length(universe) == 0 || nrow(t2g) == 0) return(empty_ora())
    res <- quietly(clusterProfiler::enricher(gene = query, universe = universe, TERM2GENE = t2g, minGSSize = min_size,
                                             maxGSSize = max_size, pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1),
                   "clusterProfiler")
    if (is.null(res)) return(empty_ora())
    r <- res@result
    if (is.null(r) || nrow(r) == 0) return(empty_ora())
    k <- as.integer(r[["Count"]])
    n <- ratio_part(r[["GeneRatio"]], 2L)
    big_m <- ratio_part(r[["BgRatio"]], 1L)
    big_n <- ratio_part(r[["BgRatio"]], 2L)
    data.frame(
        contrast_id = cid, db = db, direction = direction, gs_name = r[["ID"]], n_overlap = k, n_query = n,
        set_size = big_m, n_universe = big_n, fold_enrichment = (k / n) / (big_m / big_n),
        pvalue = r[["pvalue"]], padj = r[["p.adjust"]],
        genes = vapply(strsplit(r[["geneID"]], "/", fixed = TRUE), function(g) paste(c_sort(unname(names_of[g])), collapse = ","), character(1)))
}

round6 <- function(df, columns) {
    for (col in columns) df[[col]] <- signif(df[[col]], 6)
    df
}

gsea_tables <- list()
ora_tables  <- list()
rankings    <- list()      # rankings[[cid]][[source]]
pathway_ids <- list()      # pathway_ids[[cid]][[db]]: list of internal identifiers per set
warnings_contrast <- list()
source_of <- function(db) if (db == "custom") "custom" else "table"

for (cid in contrast_ids) {
    log_err("contrast ", cid)
    codes <- character(0)
    rankings[[cid]] <- list()
    pathway_ids[[cid]] <- list()
    gsea_parts <- list()
    ora_parts <- list()
    ora_codes <- character(0)
    for (src in names(kept[[cid]])) {
        m <- kept[[cid]][[src]]
        stats <- ranking_of(m)
        rankings[[cid]][[src]] <- stats
        if (nrow(m) > 0 && length(stats) < 2) {
            codes <- c(codes, paste0("gsea_skipped_no_finite_statistic:", cid))
            announce(paste0("gsea_skipped_no_finite_statistic:", cid), paste0("fewer than two finite values of ", rank_column,
                     " among the ", nrow(m), " mapped genes (", src, " source); GSEA is not run for this contrast"))
        }
        if (length(stats) >= 2 && any(duplicated(stats[stats != 0]))) {
            codes <- c(codes, paste0("ranking_ties:", cid))
            announce(paste0("ranking_ties:", cid), paste0("non-zero values of ", rank_column, " are tied (", src,
                     " source); tied genes are ordered by gene identifier"))
        }
    }
    for (db in dbs_analysed) {
        src <- source_of(db)
        m <- kept[[cid]][[src]]
        if (is.null(m)) next
        names_of <- setNames(m[["display"]], m[["uid"]])
        t2g <- term2gene(db, m)
        pathways <- split(t2g[["gene"]], t2g[["term"]])
        pathway_ids[[cid]][[db]] <- pathways
        stats <- rankings[[cid]][[src]]
        if (length(stats) >= 2) gsea_parts[[db]] <- run_gsea(cid, db, stats, pathways, names_of)
        universe <- m[["uid"]][!is.na(m[["padj"]])]
        # DEG rule (meta.yml): a log2FoldChange of exactly 0 is never a DEG, so all = up + down
        is_deg <- !is.na(m[["padj"]]) & m[["padj"]] < alpha & !is.na(m[["lfc"]]) & m[["lfc"]] != 0 & abs(m[["lfc"]]) >= lfc_threshold
        queries <- list(up = m[["uid"]][is_deg & m[["lfc"]] > 0], down = m[["uid"]][is_deg & m[["lfc"]] < 0], all = m[["uid"]][is_deg])
        annotated <- unique(t2g[["gene"]])
        n_query_of <- integer(0)
        for (direction in names(queries)) {
            # the query size as enricher computes it: distinct query genes found in the database's sets
            # (every query gene has a non-NA padj, so it lies in the universe). A combination below
            # --ora_min_degs is not tested (PLAN.md 14.14 item 2).
            n_query <- length(intersect(unique(queries[[direction]]), annotated))
            n_query_of[direction] <- n_query
            if (n_query < ora_min_degs) {
                code <- paste0("ora_skipped_few_degs:", cid, ":", db, ":", direction)
                ora_codes <- c(ora_codes, code)
                announce(code, paste0("the ", direction, " DEG list has ", n_query, " genes in the sets of ", db,
                                      ", fewer than --ora_min_degs ", ora_min_degs, "; ORA not run for this combination"))
                next
            }
            o_part <- run_ora(cid, db, direction, queries[[direction]], universe, t2g, names_of)
            if (nrow(o_part) > 0 && any(o_part[["n_query"]] != n_query)) {
                fail("internal check: the ORA query size of ", cid, " / ", db, " / ", direction, " is ", n_query,
                     " but enricher reports ", quote_list(unique(o_part[["n_query"]])))
            }
            ora_parts[[paste(db, direction)]] <- o_part
        }
        log_err("  ", db, ": ", length(pathways), " sets with a mapped gene; GSEA ",
                if (is.null(gsea_parts[[db]])) 0L else nrow(gsea_parts[[db]]), " tested; ORA query sizes up ", n_query_of[["up"]],
                ", down ", n_query_of[["down"]], ", all ", n_query_of[["all"]], " in a universe of ", length(universe))
    }
    g <- do.call(rbind, c(list(empty_gsea()), unname(gsea_parts)))
    o <- do.call(rbind, c(list(empty_ora()), unname(ora_parts)))
    g <- round6(g, c("es", "nes", "pvalue", "padj"))
    o <- round6(o, c("fold_enrichment", "pvalue", "padj"))
    g <- g[c_order(g[["padj"]], g[["pvalue"]], g[["db"]], g[["gs_name"]]), GSEA_COLUMNS, drop = FALSE]
    o <- o[c_order(o[["padj"]], o[["pvalue"]], o[["db"]], o[["direction"]], o[["gs_name"]]), ORA_COLUMNS, drop = FALSE]
    rownames(g) <- NULL
    rownames(o) <- NULL
    gsea_tables[[cid]] <- g
    ora_tables[[cid]] <- o
    warnings_contrast[[cid]] <- unique(c(codes, ora_codes))
}

# ---------------------------------------------------------------------------------------------
# Status (task 05 brief work item 7)
# ---------------------------------------------------------------------------------------------
is_significant <- function(p) !is.na(p) & p < alpha
n_tested <- sum(vapply(contrast_ids, function(cid) nrow(gsea_tables[[cid]]) + nrow(ora_tables[[cid]]), numeric(1)))
n_significant <- sum(vapply(contrast_ids, function(cid) sum(is_significant(gsea_tables[[cid]][["padj"]])) +
                                                          sum(is_significant(ora_tables[[cid]][["padj"]])), numeric(1)))
if (mapped_fraction == 0) {
    status <- "empty"; status_reason <- "no_mapped_genes"
} else if (n_tested == 0) {
    status <- "empty"; status_reason <- "no_sets_tested"
} else if (n_significant == 0) {
    status <- "empty"; status_reason <- "no_enriched_sets"
} else {
    status <- "ok"; status_reason <- NA_character_
}
log_err("status ", status, if (!is.na(status_reason)) paste0(" / ", status_reason) else "", ": ", n_tested, " set tests, ", n_significant, " with padj < ", alpha)

# ---------------------------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------------------------
short_label <- function(x) make.unique(ifelse(nchar(x) > 60, paste0(substr(x, 1L, 57L), "..."), x), sep = " #")
neg_log10 <- function(p) -log10(pmax(p, 1e-300))

save_plot <- function(plot, base, width, height) {
    png_path <- paste0(base, ".png")
    pdf_path <- paste0(base, ".pdf")
    ragg::agg_png(png_path, width = width, height = height, units = "in", res = 150, background = "white")
    quietly(print(plot), "ggplot2")
    grDevices::dev.off()
    grDevices::pdf(pdf_path, width = width, height = height, useDingbats = FALSE)
    quietly(print(plot), "ggplot2")
    grDevices::dev.off()
    c(png = png_path, pdf = pdf_path)
}
plot_theme <- theme_bw(base_size = 10) + theme(plot.title = element_text(size = 11), panel.grid.minor = element_blank())

gsea_dotplot <- function(d, cid, db) {
    d <- utils::head(d[c_order(d[["padj"]], d[["pvalue"]], d[["gs_name"]]), , drop = FALSE], top_n)
    d[["label"]] <- short_label(d[["gs_name"]])
    d[["label"]] <- factor(d[["label"]], levels = rev(d[["label"]]))
    d[["neg_log10_padj"]] <- neg_log10(d[["padj"]])
    ggplot(d, aes(x = .data[["nes"]], y = .data[["label"]], size = .data[["size"]], colour = .data[["neg_log10_padj"]])) +
        geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed") +
        geom_point() +
        scale_colour_viridis_c(name = "-log10 padj") +
        scale_size_area(name = "set size", max_size = 7) +
        labs(x = "normalised enrichment score (NES)", y = NULL, title = paste0("GSEA: ", cid, " (", db, ")"),
             subtitle = paste0("sets with padj < ", alpha, ", at most ", top_n, ", by padj")) +
        plot_theme
}
ora_dotplot <- function(d, cid, db) {
    d <- utils::head(d[c_order(d[["padj"]], d[["pvalue"]], d[["direction"]], d[["gs_name"]]), , drop = FALSE], top_n)
    d[["direction"]] <- factor(d[["direction"]], levels = c("up", "down", "all"))
    labels <- unique(short_label(unique(d[["gs_name"]])))
    names(labels) <- unique(d[["gs_name"]])
    d[["label"]] <- factor(labels[d[["gs_name"]]], levels = rev(labels))
    d[["neg_log10_padj"]] <- neg_log10(d[["padj"]])
    ggplot(d, aes(x = .data[["fold_enrichment"]], y = .data[["label"]], size = .data[["n_overlap"]], colour = .data[["neg_log10_padj"]])) +
        geom_point() +
        facet_grid(rows = vars(.data[["direction"]]), scales = "free_y", space = "free_y") +
        scale_colour_viridis_c(name = "-log10 padj") +
        scale_size_area(name = "DEGs in set", max_size = 7) +
        labs(x = "fold enrichment", y = NULL, title = paste0("ORA: ", cid, " (", db, ")"),
             subtitle = paste0("sets with padj < ", alpha, ", at most ", top_n, ", by padj; panels by DEG direction")) +
        plot_theme
}
dot_height <- function(n_rows, n_panels = 1L) min(40, 1.6 + 0.28 * n_rows + 0.35 * n_panels)

# ---------------------------------------------------------------------------------------------
# Tables, plots, top_pathways and the manifest, per contrast
# ---------------------------------------------------------------------------------------------
gsea_caption <- paste0("fgsea (multilevel, eps = 0) on ", rank_words, " of the genes mapped to the gene sets; sets of ",
                       min_size, " to ", max_size, " mapped genes; padj is Benjamini-Hochberg within one contrast and one database.")
deg_rule_text <- paste0("padj < ", alpha, if (lfc_threshold > 0) paste0(" and |log2FoldChange| >= ", lfc_threshold) else "",
                        "; up: log2FoldChange > 0, down: log2FoldChange < 0, all: up and down together")
ora_caption <- paste0("clusterProfiler::enricher on up, down and all DEGs (", deg_rule_text,
                      ") against the mapped genes with a non-NA padj",
                      if (ora_min_degs > 0) paste0("; a DEG list is tested in a database only when at least ", ora_min_degs,
                                                    " of its genes are in that database's gene sets (counted per database; n_query)") else "",
                      "; the background is limited to universe genes found in at least one set",
                      " of the database; sets of ", min_size, " to ", max_size, " genes; padj is Benjamini-Hochberg within one contrast, database and direction.")
# databases with at least one GSEA or ORA row in some contrast get a folder; inside it every
# contrast has its GSEA and ORA table (header only when that contrast has no row there)
db_has_rows <- function(db) {
    any(vapply(contrast_ids, function(cid) any(gsea_tables[[cid]][["db"]] == db) || any(ora_tables[[cid]][["db"]] == db), logical(1)))
}
dbs_out <- dbs_analysed[vapply(dbs_analysed, db_has_rows, logical(1))]
log_err("databases with results: ", if (length(dbs_out) > 0) quote_list(dbs_out) else "none")
rows_of <- function(d, db) {
    out <- d[d[["db"]] == db, , drop = FALSE]
    rownames(out) <- NULL
    out
}
contrast_metrics <- list()
for (cid in contrast_ids) {
    g <- gsea_tables[[cid]]
    o <- ora_tables[[cid]]
    g_sig <- g[is_significant(g[["padj"]]), , drop = FALSE]
    o_sig <- o[is_significant(o[["padj"]]), , drop = FALSE]

    for (db in dbs_out) {
        stem <- paste0(prefix, ".", cid, ".", db)
        g_path <- file.path(db_dir(db, "tables"), paste0(stem, ".gsea.tsv"))
        o_path <- file.path(db_dir(db, "tables"), paste0(stem, ".ora.tsv"))
        write_tsv(rows_of(g, db), g_path)
        write_tsv(rows_of(o, db), o_path)
        add_artifact("gsea_table", g_path, "table", "tsv", paste0("GSEA results (", db, ")"), paste0(cid, ", ", db, ": ", gsea_caption), cid, db)
        add_artifact("ora_table", o_path, "table", "tsv", paste0("ORA results (", db, ")"), paste0(cid, ", ", db, ": ", ora_caption), cid, db)

        gd <- g_sig[g_sig[["db"]] == db, , drop = FALSE]
        # enrichment curves of the (at most) five most significant GSEA sets of this database
        if (nrow(gd) > 0) {
            top <- utils::head(gd[c_order(gd[["padj"]], gd[["pvalue"]], gd[["gs_name"]]), , drop = FALSE], 5L)
            panels <- lapply(seq_len(nrow(top)), function(j) {
                set <- top[["gs_name"]][j]
                quietly(fgsea::plotEnrichment(pathway_ids[[cid]][[db]][[set]], rankings[[cid]][[source_of(db)]]), "fgsea") +
                    labs(title = paste0(db, ": ", short_label(set)),
                         subtitle = paste0("NES ", format(top[["nes"]][j], digits = 3), ", padj ", format(top[["padj"]][j], digits = 3))) +
                    plot_theme
            })
            curves <- cowplot::plot_grid(plotlist = panels, ncol = 1)
            files <- save_plot(curves, file.path(db_dir(db, "plots"), paste0(stem, ".gsea_curves")), 8, 2.4 * length(panels) + 0.4)
            curve_caption <- paste0("Running enrichment score of the ", length(panels), " most significant GSEA sets of ", cid,
                                    " in ", db, " (fgsea::plotEnrichment on ", rank_words, ").")
            add_artifact("gsea_curve", files[["png"]], "plot", "png", paste0("Enrichment curves (", db, ")"), curve_caption, cid, db)
            add_artifact("gsea_curve", files[["pdf"]], "plot", "pdf", paste0("Enrichment curves (", db, ")"), curve_caption, cid, db)

            n_rows <- min(nrow(gd), top_n)
            files <- save_plot(gsea_dotplot(gd, cid, db), file.path(db_dir(db, "plots"), paste0(stem, ".gsea_dotplot")), 9, dot_height(n_rows))
            cap <- paste0("Significant GSEA sets of ", cid, " in ", db, " (padj < ", alpha, "; at most ", top_n, " by padj): NES, set size and -log10 padj.")
            add_artifact("gsea_dotplot", files[["png"]], "plot", "png", paste0("GSEA dot plot (", db, ")"), cap, cid, db)
            add_artifact("gsea_dotplot", files[["pdf"]], "plot", "pdf", paste0("GSEA dot plot (", db, ")"), cap, cid, db)
        }
        od <- o_sig[o_sig[["db"]] == db, , drop = FALSE]
        if (nrow(od) > 0) {
            n_rows <- min(nrow(od), top_n)
            files <- save_plot(ora_dotplot(od, cid, db), file.path(db_dir(db, "plots"), paste0(stem, ".ora_dotplot")), 9,
                               dot_height(n_rows, length(unique(utils::head(od[c_order(od[["padj"]]), "direction"], top_n)))))
            cap <- paste0("Significant ORA sets of ", cid, " in ", db, " (padj < ", alpha, "; at most ", top_n,
                          " by padj): fold enrichment, DEGs in the set and -log10 padj, one panel per DEG direction.")
            add_artifact("ora_dotplot", files[["png"]], "plot", "png", paste0("ORA dot plot (", db, ")"), cap, cid, db)
            add_artifact("ora_dotplot", files[["pdf"]], "plot", "pdf", paste0("ORA dot plot (", db, ")"), cap, cid, db)
        }
    }

    # top_pathways (PLAN.md 6.7, 14.7 item 6): one entry per (db, gs_name), best padj first
    cand <- rbind(
        data.frame(db = g_sig[["db"]], gs_name = g_sig[["gs_name"]], method = rep("gsea", nrow(g_sig)),
                   direction = g_sig[["direction"]], nes = g_sig[["nes"]], padj = g_sig[["padj"]]),
        data.frame(db = o_sig[["db"]], gs_name = o_sig[["gs_name"]], method = rep("ora", nrow(o_sig)),
                   direction = o_sig[["direction"]], nes = rep(NA_real_, nrow(o_sig)), padj = o_sig[["padj"]]))
    cand <- cand[cand[["direction"]] %in% c("up", "down"), , drop = FALSE]
    cand <- cand[c_order(cand[["db"]], cand[["gs_name"]], cand[["padj"]], cand[["method"]]), , drop = FALSE]
    cand <- cand[!duplicated(cand[, c("db", "gs_name")]), , drop = FALSE]
    cand <- utils::head(cand[c_order(cand[["padj"]], cand[["db"]], cand[["gs_name"]]), , drop = FALSE], 5L)
    top_pathways <- lapply(seq_len(nrow(cand)), function(j) list(
        db = cand[["db"]][j], gs_name = cand[["gs_name"]][j], method = cand[["method"]][j],
        direction = cand[["direction"]][j], nes = cand[["nes"]][j], padj = cand[["padj"]][j]))
    contrast_metrics[[length(contrast_metrics) + 1L]] <- list(contrast_id = cid, top_pathways = top_pathways)
}

warnings_out <- unique(c(warnings_db, unlist(lapply(contrast_ids, function(cid) warnings_contrast[[cid]]))))
write_manifest(status, status_reason, mapped_fraction, contrast_metrics, warnings_out)
write_versions()
log_err("done: ", length(contrast_ids), " contrast(s), databases ", quote_list(dbs_analysed), ", ", length(artifacts), " artifacts")
