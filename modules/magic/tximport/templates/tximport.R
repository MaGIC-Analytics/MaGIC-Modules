#!/usr/bin/env Rscript

# TXIMPORT (magic): Salmon quantification directories and a transcript-to-gene table to the
# merged tables nf-core/rnaseq writes (gene counts, TPM and lengths, gene counts scaled and
# length-scaled, transcript counts and TPM) plus the gene-level tximport list.
#
# Nextflow renders this file as a template before R runs it: this script therefore uses no
# dollar sign and no backslash of its own. Tab and newline come from intToUtf8().

invisible(Sys.setlocale("LC_COLLATE", "C"))
# tximport draws no random numbers; the seed only makes the random state defined
set.seed(42)
options(warn = 1, stringsAsFactors = FALSE)

suppressPackageStartupMessages(library(tximport))

TAB <- intToUtf8(9L)
NL  <- intToUtf8(10L)
DOLLAR <- intToUtf8(36L)

input_error <- function(...) {
    cat("TXIMPORT input error: ", ..., NL, sep = "", file = stderr())
    quit(save = "no", status = 1)
}

log_line <- function(...) cat("[tximport] ", ..., NL, sep = "", file = stderr())

# An unset ext.prefix arrives as the text "null"
nf_text <- function(x) if (is.null(x) || length(x) == 0 || x %in% c("", "null", "[]")) "" else x

prefix <- nf_text("${task.ext.prefix}")
if (prefix == "") prefix <- "${meta.id}"
tx2gene_file <- "${tx2gene}"
process_name <- "${task.process}"

c_sort <- function(x) sort(x, method = "radix")   # byte order, independent of the locale

# ---------------------------------------------------------------------------------------------
# Quantification directories: quants/<sample ID>/quant.sf
# ---------------------------------------------------------------------------------------------
entries <- list.files("quants", all.files = FALSE, no.. = TRUE)
if (length(entries) == 0) input_error("no Salmon quantification directory was staged under quants/")
for (entry in entries) {
    if (!dir.exists(file.path("quants", entry))) {
        input_error("'", entry, "' is not a directory; every input must be a Salmon quantification directory named by its sample ID")
    }
    if (!file.exists(file.path("quants", entry, "quant.sf"))) {
        input_error("directory '", entry, "' has no quant.sf")
    }
}
samples <- c_sort(entries)
files <- file.path("quants", samples, "quant.sf")
names(files) <- samples

# ---------------------------------------------------------------------------------------------
# tx2gene: header row, then transcript ID, gene ID and (optionally) gene name, read by position
# ---------------------------------------------------------------------------------------------
map <- tryCatch(
    utils::read.delim(tx2gene_file, header = TRUE, sep = TAB, quote = "", comment.char = "",
                      colClasses = "character", na.strings = character(0), check.names = FALSE,
                      fill = TRUE, strip.white = TRUE),
    error = function(e) input_error("cannot read tx2gene file '", tx2gene_file, "': ", conditionMessage(e))
)
if (ncol(map) < 2) input_error("tx2gene file '", tx2gene_file, "' needs at least two tab-separated columns (transcript ID, gene ID)")
map_tx   <- map[[1]]
map_gene <- map[[2]]
map_name <- if (ncol(map) >= 3) map[[3]] else rep(NA_character_, nrow(map))
usable <- !is.na(map_tx) & map_tx != "" & !is.na(map_gene) & map_gene != ""
map_tx <- map_tx[usable]; map_gene <- map_gene[usable]; map_name <- map_name[usable]
if (length(map_tx) == 0) input_error("tx2gene file '", tx2gene_file, "' has no data row with a transcript ID and a gene ID")
pair <- paste(map_tx, map_gene, sep = TAB)
first_pair <- !duplicated(pair)
tx2gene <- data.frame(TXNAME = map_tx[first_pair], GENEID = map_gene[first_pair])

# ---------------------------------------------------------------------------------------------
# Transcript-level import: every quant.sf is read once, here; the gene-level tables are all
# summarised from this object. Row names are the quantified transcript IDs in quant.sf order.
# ---------------------------------------------------------------------------------------------
txi_tx <- tryCatch(
    tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "no"),
    error = function(e) input_error("cannot import the Salmon quantification files: ", conditionMessage(e))
)
quant_ids <- rownames(txi_tx[["counts"]])
if (is.null(quant_ids) || length(quant_ids) == 0) input_error("quants/", samples[1], "/quant.sf holds no transcript")
n_matched <- sum(quant_ids %in% tx2gene[["TXNAME"]])

# Exact matching first. Only when it matches nothing, repeat it with a trailing version suffix
# (a dot followed by digits at the end of the ID) removed on both sides, and say so. nf-core custom/tx2gene writes unversioned IDs when only a version-free match works.
if (n_matched == 0) {
    strip_version <- function(x) sub(paste0("[.][0-9]+", DOLLAR), "", x)
    check_collision <- function(ids, where) {
        ids <- unique(ids)
        stripped <- strip_version(ids)
        clash <- stripped[duplicated(stripped)]
        if (length(clash) > 0) {
            pair <- c_sort(ids[stripped == clash[1]])[1:2]
            input_error("no transcript ID matched the tx2gene table exactly, and removing version suffixes would make different transcript IDs of ",
                        where, " identical (for example '", pair[1], "' and '", pair[2], "'); the match is ambiguous, so nothing is guessed")
        }
    }
    check_collision(quant_ids, paste0("quants/", samples[1], "/quant.sf"))
    check_collision(tx2gene[["TXNAME"]], paste0("the tx2gene file '", tx2gene_file, "'"))
    quant_stripped <- strip_version(quant_ids)
    map_stripped <- strip_version(tx2gene[["TXNAME"]])
    n_matched <- sum(quant_stripped %in% map_stripped)
    cat("TXIMPORT WARNING: transcript_version_suffixes_removed - no transcript ID of the quantification files matched the tx2gene table exactly (0 of ",
        length(quant_ids), " matched); matching was repeated with trailing version suffixes ('.<digits>') removed from the transcript IDs of both the quantification files and the tx2gene table: ",
        n_matched, " of ", length(quant_ids), " matched", NL, sep = "", file = stderr())
    if (n_matched > 0) {
        # rename the map's transcripts to the quantification IDs they match
        tx2gene[["TXNAME"]] <- quant_ids[match(map_stripped, quant_stripped)]
        tx2gene <- tx2gene[!is.na(tx2gene[["TXNAME"]]), , drop = FALSE]
    }
}
if (n_matched == 0) {
    input_error("no transcript ID of quants/", samples[1], "/quant.sf (for example '", quant_ids[1],
                "') matches the first column of the tx2gene file '", tx2gene_file, "', also not after removing version suffixes")
}
n_unmatched <- length(quant_ids) - n_matched
log_line(n_unmatched, " of ", length(quant_ids), " transcripts in the quantification files have no tx2gene entry and are dropped",
         " from the gene-level tables (they stay in the transcript tables)")

# gene of each quantified transcript (first tx2gene row, as tximport's cleanTx2Gene keeps); a
# transcript without a tx2gene entry is its own gene_id in the transcript tables (nf-core/rnaseq)
tx_gene <- tx2gene[["GENEID"]][match(quant_ids, tx2gene[["TXNAME"]])]
unmapped <- is.na(tx_gene)
tx_gene[unmapped] <- quant_ids[unmapped]

# ---------------------------------------------------------------------------------------------
# Gene level, unscaled counts: the txi list (DESeqDataSetFromTximport attaches length offsets
# only for countsFromAbundance = "no"). tximport(txOut = FALSE) is this same summarizeToGene()
# call on the transcript-level import.
# ---------------------------------------------------------------------------------------------
txi <- summarizeToGene(txi_tx, tx2gene = tx2gene, countsFromAbundance = "no")

gene_ids <- c_sort(rownames(txi[["counts"]]))
for (element in c("abundance", "counts", "length")) {
    txi[[element]] <- txi[[element]][gene_ids, samples, drop = FALSE]
}

# Scaled gene counts as nf-core/rnaseq derives them: summarizeToGene() with countsFromAbundance
# "scaledTPM" and "lengthScaledTPM" on a tx2gene table in which every transcript without an
# entry is a gene of its own, so the scaling to library size counts its reads too; those
# one-transcript genes are then removed. Their keys start with a control character, so they
# cannot coincide with a real gene ID.
if (any(unmapped)) {
    tx2gene_scaling <- rbind(tx2gene, data.frame(TXNAME = quant_ids[unmapped],
                                                 GENEID = paste0(intToUtf8(1L), quant_ids[unmapped])))
} else {
    tx2gene_scaling <- tx2gene
}
scaled_counts <- function(method) {
    gi <- suppressMessages(summarizeToGene(txi_tx, tx2gene = tx2gene_scaling, countsFromAbundance = method))
    gi[["counts"]][gene_ids, samples, drop = FALSE]
}
counts_scaled        <- scaled_counts("scaledTPM")
counts_length_scaled <- scaled_counts("lengthScaledTPM")

# first name the map gives for each gene; the gene ID when there is none
name_by_gene <- map_name[!duplicated(map_gene)]
names(name_by_gene) <- map_gene[!duplicated(map_gene)]
gene_names <- unname(name_by_gene[gene_ids])
missing_name <- is.na(gene_names) | gene_names == ""
gene_names[missing_name] <- gene_ids[missing_name]

write_matrix <- function(mat, path) {
    out <- data.frame(gene_id = gene_ids, gene_name = gene_names, check.names = FALSE)
    out <- cbind(out, as.data.frame(mat, check.names = FALSE))
    utils::write.table(out, path, sep = TAB, quote = FALSE, row.names = FALSE, col.names = TRUE,
                       na = "NA", eol = NL)
}

# transcript tables in nf-core/rnaseq's layout: tx, gene_id, then the samples; every quantified
# transcript is a row, in quant.sf order
write_tx_matrix <- function(mat, path) {
    out <- data.frame(tx = quant_ids, gene_id = tx_gene, check.names = FALSE)
    out <- cbind(out, as.data.frame(mat[quant_ids, samples, drop = FALSE], check.names = FALSE))
    utils::write.table(out, path, sep = TAB, quote = FALSE, row.names = FALSE, col.names = TRUE,
                       na = "NA", eol = NL)
}

write_matrix(txi[["counts"]],     paste0(prefix, ".gene_counts.tsv"))
write_matrix(txi[["abundance"]],  paste0(prefix, ".gene_tpm.tsv"))
write_matrix(txi[["length"]],     paste0(prefix, ".gene_lengths.tsv"))
write_matrix(counts_scaled,        paste0(prefix, ".gene_counts_scaled.tsv"))
write_matrix(counts_length_scaled, paste0(prefix, ".gene_counts_length_scaled.tsv"))
write_tx_matrix(txi_tx[["counts"]],    paste0(prefix, ".transcript_counts.tsv"))
write_tx_matrix(txi_tx[["abundance"]], paste0(prefix, ".transcript_tpm.tsv"))
saveRDS(txi, paste0(prefix, ".txi.rds"))
log_line(length(gene_ids), " genes, ", length(quant_ids), " transcripts, ", length(samples), " samples")

writeLines(c(
    paste0('"', process_name, '":'),
    paste0("    r-base: ", paste(R.version[["major"]], R.version[["minor"]], sep = ".")),
    paste0("    bioconductor-tximport: ", as.character(utils::packageVersion("tximport")))
), "versions.yml")
