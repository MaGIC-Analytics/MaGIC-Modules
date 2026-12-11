#!/usr/bin/env Rscript

# STRING_PPI (magic): per-contrast DE tables to one bundle directory <prefix>.string_ppi/ with a
# STRING protein-interaction network of the top DEGs of each contrast (PLAN.md 6.7, 6.9, 7.5,
# 14.7, 14.8; task 06 brief sections 4 and 5 item 4). The network is built from the bundled (or
# a staged) edges/nodes table with igraph; no STRING client package and no network access are used.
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
analysis_id   <- "${meta.id}"
process_name  <- "${task.process}"
results_text  <- nf_text("${results}")
string_db_dir <- nf_text("${string_db}")
args_text     <- nf_text(r"---(${task.ext.args})---")

# ---------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------
input_error <- function(...) {
    cat("STRING_PPI error: ", ..., NL, sep = "", file = stderr())
    quit(save = "no", status = 1)
}
log_out <- function(...) cat("[string_ppi] ", ..., NL, sep = "")

full_match <- function(pattern, x) grepl(paste0("^(?:", pattern, ")", DOLLAR), x, perl = TRUE)
ID_PATTERN <- "[A-Za-z0-9_.-]{1,64}"
c_order <- function(...) order(..., method = "radix", na.last = TRUE)
strip_version <- function(x) sub(paste0("[.][0-9]+", DOLLAR), "", x)
sig6 <- function(x) signif(x, 6)
read_gz <- function(path) {
    data.table::fread(cmd = paste("gzip -dc", shQuote(path)), sep = TAB, quote = "",
                      colClasses = "character", na.strings = NULL, showProgress = FALSE)
}

# ---------------------------------------------------------------------------------------------
# Options (ext.args): --key value pairs
# ---------------------------------------------------------------------------------------------
tokens <- if (args_text == "") character(0) else strsplit(trimws(args_text), "[[:space:]]+")[[1]]
option_list <- list(
    make_option("--species",       type = "character", default = NA_character_),
    make_option("--score",         type = "character", default = "700"),
    make_option("--top_n",         type = "character", default = "100"),
    make_option("--alpha",         type = "character", default = "0.05"),
    make_option("--lfc_threshold", type = "character", default = "0")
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
parse_integer <- function(name, lower, upper = .Machine[["integer.max"]]) {
    text <- opt[[name]]
    if (!full_match(INTEGER_PATTERN, text) || as.numeric(text) < lower || as.numeric(text) > upper) {
        input_error("--", name, " must be an integer from ", lower,
                    if (upper < .Machine[["integer.max"]]) paste0(" to ", upper) else " or more", "; got '", text, "'")
    }
    as.integer(text)
}

species <- opt[["species"]]
if (is.na(species)) input_error("--species is required (human, mouse or other)")
if (!species %in% c("human", "mouse", "other")) input_error("--species must be human, mouse or other; got '", species, "'")
score_cut     <- parse_integer("score", 0L, 1000L)
top_n         <- parse_integer("top_n", 1L)
alpha         <- parse_number("alpha", 0, FALSE, 1)
lfc_threshold <- parse_number("lfc_threshold", 0, TRUE)
# DEG rule (PLAN.md 14.17 item 6; the same in deseq2, de/plots and pathway): padj < alpha,
# log2FoldChange neither NA nor 0, |log2FoldChange| >= lfc_threshold; direction up for
# log2FoldChange > 0, down for < 0. The text names no fold-change cut-off when the threshold is 0.
deg_rule_text <- paste0("padj < ", alpha, if (lfc_threshold > 0) paste0(", |log2FoldChange| >= ", lfc_threshold) else "")

# ---------------------------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------------------------
data_dir <- Sys.getenv("MAGIC_DATA_DIR", "/opt/magic/data")
if (data_dir == "") data_dir <- "/opt/magic/data"

bundle <- paste0(prefix, ".string_ppi")
dir.create(bundle, showWarnings = FALSE)
table_path <- function(name) file.path(bundle, "tables", paste0(prefix, ".", name))
plot_base  <- function(name) file.path(bundle, "plots", paste0(prefix, ".", name))

write_tsv <- function(df, path) {
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    utils::write.table(df, path, sep = TAB, quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA", eol = NL)
}

artifacts <- list()
add_artifact <- function(kind, path, type, format, title, caption, contrast_id = NA_character_) {
    id <- paste0("string_ppi.", kind)
    if (!is.na(contrast_id)) id <- paste0(id, ".", contrast_id)
    if (type == "plot") id <- paste0(id, ".", format)
    artifacts[[length(artifacts) + 1]] <<- list(
        id = id, type = type, format = format, path = substring(path, nchar(bundle) + 2L),
        section = "string_ppi", kind = kind, contrast_id = contrast_id, title = title, caption = caption)
}

warnings_out <- character(0)

string_source  <- if (string_db_dir != "") "custom" else if (species %in% c("human", "mouse")) "bundled" else "none"
string_version <- NA_character_
score_floor    <- NA_real_
if (string_source == "bundled") {
    manifest_file <- file.path(data_dir, "string", "MANIFEST.json")
    if (!file.exists(manifest_file)) input_error("the bundled STRING manifest ", manifest_file, " is missing from the image")
    string_manifest <- jsonlite::fromJSON(manifest_file)
    string_version <- as.character(string_manifest[["string_version"]])
    score_floor    <- as.numeric(string_manifest[["score_floor"]])
}

write_versions <- function() {
    lines <- c(
        paste0('"', process_name, '":'),
        paste0("    r-base: ", paste(R.version[["major"]], R.version[["minor"]], sep = ".")),
        paste0("    r-igraph: ", as.character(utils::packageVersion("igraph"))),
        paste0("    r-ggraph: ", as.character(utils::packageVersion("ggraph")))
    )
    if (string_source == "bundled") lines <- c(lines, paste0('    string-data: "', string_version, '"'))
    writeLines(lines, "versions.yml")
}

write_manifest <- function(status, status_reason, mapped_fraction) {
    manifest <- list(
        schema_version = "1.0",
        module = "string_ppi",
        analysis_id = analysis_id,
        status = status,
        status_reason = status_reason,
        params = list(
            species = species,
            score = score_cut,
            top_n = top_n,
            alpha = alpha,
            lfc_threshold = lfc_threshold,
            string_source = string_source,
            string_version = string_version
        ),
        artifacts = artifacts,
        metrics = list(mapped_fraction = mapped_fraction),
        warnings = I(as.character(warnings_out))
    )
    json <- jsonlite::toJSON(manifest, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = TRUE)
    writeLines(json, file.path(bundle, "manifest.json"))
}

finish <- function(status, status_reason, mapped_fraction) {
    write_manifest(status, status_reason, mapped_fraction)
    write_versions()
    log_out("status ", status, if (!is.na(status_reason)) paste0(" (", status_reason, ")") else "")
    quit(save = "no", status = 0)
}

# ---------------------------------------------------------------------------------------------
# 1. No contrast at all (DESEQ2 could test none): skipped / no_contrasts
# ---------------------------------------------------------------------------------------------
result_files <- if (results_text == "") character(0) else strsplit(results_text, " ", fixed = TRUE)[[1]]
result_files <- result_files[result_files != ""]
if (length(result_files) == 0) {
    log_out("no DE results table was given")
    finish("skipped", "no_contrasts", NA_real_)
}

# ---------------------------------------------------------------------------------------------
# 2. Resolve the STRING tables
# ---------------------------------------------------------------------------------------------
if (string_source == "none") {
    log_out("--species other and no string_db directory: no STRING tables to use")
    finish("skipped", "no_reference_data", NA_real_)
}
tables_dir <- if (string_source == "custom") string_db_dir else file.path(data_dir, "string", species)
where <- if (string_source == "custom") paste0("the string_db directory '", basename(string_db_dir), "'") else paste0("the bundled STRING directory ", tables_dir)
missing_files <- c("edges.tsv.gz", "nodes.tsv.gz")[!file.exists(file.path(tables_dir, c("edges.tsv.gz", "nodes.tsv.gz")))]
if (length(missing_files) > 0) input_error(where, " lacks ", paste(missing_files, collapse = " and "))

# ---------------------------------------------------------------------------------------------
# 3. Contrast IDs from the file names (PLAN.md 14.6 item 7)
# ---------------------------------------------------------------------------------------------
SUFFIX <- ".deseq2.results.tsv"
contrast_ids <- vapply(result_files, function(f) {
    name <- basename(f)
    if (!endsWith(name, SUFFIX) || nchar(name) == nchar(SUFFIX)) input_error("results file '", name, "' does not end in ", SUFFIX)
    rest <- substr(name, 1L, nchar(name) - nchar(SUFFIX))
    if (startsWith(rest, paste0(prefix, ".")) && nchar(rest) > nchar(prefix) + 1L) rest <- substring(rest, nchar(prefix) + 2L)
    if (!full_match(ID_PATTERN, rest)) input_error("results file '", name, "' gives the contrast ID '", rest, "', which does not match ", ID_PATTERN)
    rest
}, character(1), USE.NAMES = FALSE)
if (anyDuplicated(contrast_ids)) {
    dup <- unique(contrast_ids[duplicated(contrast_ids)])
    input_error("duplicated contrast ID(s) ", paste(dup, collapse = ", "), " from the results files ",
                paste(basename(result_files[contrast_ids %in% dup]), collapse = ", "))
}
o <- c_order(contrast_ids)
contrast_ids <- contrast_ids[o]
result_files <- result_files[o]

RESULT_COLUMNS <- c("gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "log2FoldChange_shrunk")
read_results <- function(path) {
    df <- tryCatch(
        utils::read.delim(path, header = TRUE, sep = TAB, quote = "", comment.char = "",
                          colClasses = "character", na.strings = character(0), check.names = FALSE),
        error = function(e) input_error("cannot read the results file '", basename(path), "': ", conditionMessage(e))
    )
    missing_cols <- setdiff(RESULT_COLUMNS, names(df))
    if (length(missing_cols) > 0) input_error("the results file '", basename(path), "' lacks the column(s) ", paste(missing_cols, collapse = ", "))
    if (anyDuplicated(df[["gene_id"]])) input_error("the results file '", basename(path), "' has duplicated gene_id values")
    to_num <- function(x) suppressWarnings(as.numeric(ifelse(x == "NA" | x == "", NA, x)))
    data.frame(gene_id = df[["gene_id"]], gene_name = df[["gene_name"]],
               log2FoldChange = to_num(df[["log2FoldChange"]]), stat = to_num(df[["stat"]]),
               padj = to_num(df[["padj"]]))
}
results <- lapply(result_files, read_results)

# ---------------------------------------------------------------------------------------------
# Node and edge tables
# ---------------------------------------------------------------------------------------------
nodes <- read_gz(file.path(tables_dir, "nodes.tsv.gz"))
miss <- setdiff(c("string_id", "ensembl_gene", "gene_symbol"), names(nodes))
if (length(miss) > 0) input_error("nodes.tsv.gz in ", where, " lacks the column(s) ", paste(miss, collapse = ", "))
edges <- read_gz(file.path(tables_dir, "edges.tsv.gz"))
miss <- setdiff(c("ensembl_gene_a", "ensembl_gene_b", "combined_score"), names(edges))
if (length(miss) > 0) input_error("edges.tsv.gz in ", where, " lacks the column(s) ", paste(miss, collapse = ", "))
edges <- data.frame(a = edges[["ensembl_gene_a"]], b = edges[["ensembl_gene_b"]],
                    score = suppressWarnings(as.numeric(edges[["combined_score"]])))
if (any(is.na(edges[["score"]]))) input_error("edges.tsv.gz in ", where, " has a non-numeric combined_score")
nodes <- as.data.frame(nodes)[nodes[["ensembl_gene"]] != "", c("string_id", "ensembl_gene", "gene_symbol")]
log_out("STRING tables: ", nrow(nodes), " nodes, ", nrow(edges), " edges (", string_source, ")")

if (string_source == "bundled" && !is.na(score_floor) && score_cut < score_floor) {
    warnings_out <- c(warnings_out, paste0("score_below_bundled_floor:", format(score_floor)))
    log_out("--score ", score_cut, " is below the bundled table's floor of ", format(score_floor),
            ": the bundled table holds no edge scored below the floor")
}

ns <- nodes[c_order(nodes[["ensembl_gene"]], nodes[["string_id"]]), ]
ns <- ns[!duplicated(ns[["ensembl_gene"]]), ]
string_id_of <- setNames(ns[["string_id"]], ns[["ensembl_gene"]])
sy <- nodes[nodes[["gene_symbol"]] != "", ]
sy <- sy[c_order(sy[["gene_symbol"]], sy[["ensembl_gene"]]), ]
sy <- sy[!duplicated(sy[["gene_symbol"]]), ]
ensembl_of_symbol <- setNames(sy[["ensembl_gene"]], sy[["gene_symbol"]])

map_genes <- function(gene_id, gene_name) {
    stripped <- strip_version(gene_id)
    by_ensembl <- stripped %in% names(string_id_of)
    by_symbol <- !by_ensembl & gene_name %in% names(ensembl_of_symbol)
    key <- rep(NA_character_, length(gene_id))
    key[by_ensembl] <- stripped[by_ensembl]
    key[by_symbol] <- unname(ensembl_of_symbol[gene_name[by_symbol]])
    matched_by <- ifelse(by_ensembl, "ensembl", ifelse(by_symbol, "symbol", NA_character_))
    list(key = key, matched_by = matched_by)
}

# ---------------------------------------------------------------------------------------------
# Plot helpers
# ---------------------------------------------------------------------------------------------
save_plot <- function(plot, base, width, height) {
    dir.create(dirname(base), showWarnings = FALSE, recursive = TRUE)
    ragg::agg_png(paste0(base, ".png"), width = width, height = height, units = "in", res = 150)
    print(plot)
    invisible(grDevices::dev.off())
    grDevices::pdf(paste0(base, ".pdf"), width = width, height = height, useDingbats = FALSE)
    print(plot)
    invisible(grDevices::dev.off())
}
DIRECTION_COLOURS <- c(up = "#B2182B", down = "#2166AC")

network_plot <- function(graph, cid) {
    suppressPackageStartupMessages(library(ggraph))
    set.seed(1)
    # Fruchterman-Reingold per connected component, components packed side by side (plain
    # layout_with_fr pushes small components to the far corners)
    layout <- igraph::layout_components(graph, layout = igraph::layout_with_fr)
    ggraph::ggraph(graph, layout = "manual", x = layout[, 1], y = layout[, 2]) +
        ggraph::geom_edge_link(ggplot2::aes(edge_alpha = weight), colour = "grey45", show.legend = FALSE) +
        ggraph::scale_edge_alpha(range = c(0.35, 1)) +
        ggraph::geom_node_point(ggplot2::aes(colour = direction), size = 3.5) +
        ggraph::geom_node_text(ggplot2::aes(label = label), repel = TRUE, size = 3, seed = 1, max.overlaps = Inf) +
        ggplot2::scale_colour_manual(values = DIRECTION_COLOURS, name = "Direction") +
        ggplot2::labs(title = paste0("STRING network: ", cid),
                      subtitle = paste0("top DEGs with at least one edge, combined score >= ", score_cut)) +
        ggraph::theme_graph(base_family = "sans")
}

# ---------------------------------------------------------------------------------------------
# 4 to 6. Per contrast: DEGs, top_n selection, mapping, network
# ---------------------------------------------------------------------------------------------
NODE_COLUMNS <- c("gene_id", "gene_name", "ensembl_gene", "string_id", "matched_by", "log2FoldChange", "padj", "direction", "degree")
EDGE_COLUMNS <- c("gene_id_a", "gene_id_b", "gene_name_a", "gene_name_b", "combined_score")
source_text <- if (string_source == "bundled") paste0("STRING v", string_version, " (bundled ", species, " table)") else "the staged STRING tables"

summary_rows <- list()
selected_all <- character(0)
mapped_all <- character(0)
for (i in seq_along(contrast_ids)) {
    cid <- contrast_ids[i]
    r <- results[[i]]
    is_deg <- !is.na(r[["padj"]]) & !is.na(r[["log2FoldChange"]]) & r[["padj"]] < alpha & r[["log2FoldChange"]] != 0 &
        abs(r[["log2FoldChange"]]) >= lfc_threshold
    deg <- r[is_deg, , drop = FALSE]
    deg <- deg[c_order(deg[["padj"]], -abs(deg[["log2FoldChange"]]), deg[["gene_id"]]), , drop = FALSE]
    selected <- deg[seq_len(min(nrow(deg), top_n)), , drop = FALSE]
    mapping <- map_genes(selected[["gene_id"]], selected[["gene_name"]])
    selected[["key"]] <- mapping[["key"]]
    selected[["matched_by"]] <- mapping[["matched_by"]]
    selected_all <- c(selected_all, selected[["gene_id"]])
    mapped_all <- c(mapped_all, selected[["gene_id"]][!is.na(selected[["key"]])])
    n_mapped <- sum(!is.na(selected[["key"]]))

    status <- if (nrow(deg) == 0) "no_degs" else if (n_mapped == 0) "no_mapped_genes" else NA_character_
    n_connected <- 0L
    n_edges <- 0L
    if (is.na(status)) {
        mapped <- selected[!is.na(selected[["key"]]), , drop = FALSE]
        # duplicates (same node): larger |stat| (NA lowest), then larger |log2FoldChange|, then gene_id
        mapped <- mapped[c_order(mapped[["key"]], -abs(mapped[["stat"]]), -abs(mapped[["log2FoldChange"]]), mapped[["gene_id"]]), , drop = FALSE]
        mapped <- mapped[!duplicated(mapped[["key"]]), , drop = FALSE]
        keys <- mapped[["key"]]
        e <- edges[edges[["a"]] %in% keys & edges[["b"]] %in% keys & edges[["score"]] >= score_cut, , drop = FALSE]
        names(e) <- c("from", "to", "weight")
        graph <- igraph::graph_from_data_frame(e, directed = FALSE, vertices = data.frame(name = keys))
        graph <- igraph::simplify(graph, remove.multiple = TRUE, remove.loops = TRUE, edge.attr.comb = list(weight = "max"))
        degree <- igraph::degree(graph)[keys]

        gid  <- setNames(mapped[["gene_id"]], keys)
        gnam <- setNames(mapped[["gene_name"]], keys)
        node_table <- data.frame(
            gene_id = mapped[["gene_id"]], gene_name = mapped[["gene_name"]], ensembl_gene = keys,
            string_id = unname(string_id_of[keys]), matched_by = mapped[["matched_by"]],
            log2FoldChange = sig6(mapped[["log2FoldChange"]]), padj = sig6(mapped[["padj"]]),
            direction = ifelse(mapped[["log2FoldChange"]] > 0, "up", "down"), degree = as.integer(degree))
        node_table <- node_table[c_order(-node_table[["degree"]], node_table[["gene_id"]]), NODE_COLUMNS]

        el <- igraph::as_data_frame(graph, what = "edges")
        if (nrow(el) > 0) {
            ida <- unname(gid[el[["from"]]]); idb <- unname(gid[el[["to"]]])
            swap <- ida > idb
            ka <- ifelse(swap, el[["to"]], el[["from"]]); kb <- ifelse(swap, el[["from"]], el[["to"]])
            edge_table <- data.frame(gene_id_a = unname(gid[ka]), gene_id_b = unname(gid[kb]),
                                     gene_name_a = unname(gnam[ka]), gene_name_b = unname(gnam[kb]),
                                     combined_score = sig6(el[["weight"]]))
            edge_table <- edge_table[c_order(edge_table[["gene_id_a"]], edge_table[["gene_id_b"]]), EDGE_COLUMNS]
        } else {
            edge_table <- data.frame(gene_id_a = character(0), gene_id_b = character(0), gene_name_a = character(0),
                                     gene_name_b = character(0), combined_score = numeric(0))
        }
        n_edges <- nrow(edge_table)
        n_connected <- sum(node_table[["degree"]] > 0)
        status <- if (n_edges > 0) "ok" else "no_edges"

        node_file <- table_path(paste0(cid, ".string_ppi.nodes.tsv"))
        edge_file <- table_path(paste0(cid, ".string_ppi.edges.tsv"))
        write_tsv(node_table, node_file)
        write_tsv(edge_table, edge_file)
        add_artifact("ppi_node_table", node_file, "table", "tsv", paste0("PPI nodes: ", cid),
                     paste0("Top DEGs of ", cid, " (", deg_rule_text,
                            ", at most ", top_n, ") mapped to ", source_text, "; degree counts edges with combined score >= ", score_cut, "."),
                     contrast_id = cid)
        add_artifact("ppi_edge_table", edge_file, "table", "tsv", paste0("PPI edges: ", cid),
                     paste0("STRING edges between the mapped top DEGs of ", cid, " with combined score >= ", score_cut, ", each pair once."),
                     contrast_id = cid)
        if (n_edges > 0) {
            connected <- keys[degree > 0]
            sub <- igraph::induced_subgraph(graph, connected)
            vnames <- igraph::vertex_attr(sub, "name")
            sub <- igraph::set_vertex_attr(sub, "label", value = unname(gnam[vnames]))
            sub <- igraph::set_vertex_attr(sub, "direction",
                                           value = factor(node_table[["direction"]][match(vnames, node_table[["ensembl_gene"]])], levels = c("up", "down")))
            side <- min(12, max(6, 4 + sqrt(length(connected))))
            base <- plot_base(paste0(cid, ".string_ppi.network"))
            save_plot(network_plot(sub, cid), base, side + 1, side)
            caption <- paste0("Mapped top DEGs of ", cid, " with at least one STRING edge (combined score >= ", score_cut,
                              "), labelled by gene name and coloured by direction (up: higher in the target level).")
            add_artifact("ppi_network", paste0(base, ".png"), "plot", "png", paste0("PPI network: ", cid), caption, contrast_id = cid)
            add_artifact("ppi_network", paste0(base, ".pdf"), "plot", "pdf", paste0("PPI network: ", cid), caption, contrast_id = cid)
        }
    }
    log_out(cid, ": ", nrow(deg), " DEGs, ", nrow(selected), " selected, ", n_mapped, " mapped, ",
            n_connected, " connected, ", n_edges, " edges (", status, ")")
    summary_rows[[i]] <- data.frame(contrast_id = cid, n_degs = nrow(deg), n_selected = nrow(selected),
                                    n_mapped = n_mapped, n_nodes_connected = n_connected, n_edges = n_edges, status = status)
}

summary_table <- do.call(rbind, summary_rows)
summary_file <- table_path("string_ppi_summary.tsv")
write_tsv(summary_table, summary_file)
add_artifact("ppi_summary_table", summary_file, "table", "tsv", "PPI summary",
             paste0("One row per contrast: DEGs (", deg_rule_text, "), top DEGs selected (at most ",
                    top_n, "), selected DEGs mapped to STRING, connected nodes and edges (combined score >= ", score_cut, ")."))

# ---------------------------------------------------------------------------------------------
# 7. Overall status
# ---------------------------------------------------------------------------------------------
n_selected_distinct <- length(unique(selected_all))
mapped_fraction <- if (n_selected_distinct == 0) NA_real_ else length(unique(mapped_all)) / n_selected_distinct
statuses <- summary_table[["status"]]
if (any(statuses == "ok")) {
    finish("ok", NA_character_, mapped_fraction)
} else if (all(statuses == "no_degs")) {
    finish("empty", "no_degs", mapped_fraction)
} else if (length(mapped_all) == 0) {
    finish("empty", "no_mapped_genes", mapped_fraction)
} else {
    finish("empty", "no_edges", mapped_fraction)
}
