#!/usr/bin/env python3
# SC_QC (magic): the quality of the cells of one sample, and which of them are kept. Reads the
# object of SC_SAMPLES and writes tables, never an object: <prefix>.qc.tsv.gz (every metric, one flag
# per gate, qc_pass and keep), <prefix>.qc_summary.json, <prefix>.embedding.tsv.gz (a preliminary PCA,
# UMAP and Leiden clustering of all called cells) and <prefix>.markers.tsv (the top genes of the
# clusters).
#
# Metrics are computed on the unmodified counts, layers["raw_counts"]. Medians and MADs are those of
# all called cells of the sample, whatever a gate or a doublet caller says of them. A MAD is the
# median of the absolute deviations from the median, without a factor (MAD_CONSTANT): --qc_nmads counts
# plain MADs.
#
# A gate is one direction of one metric (GATES). Where a metric has a MAD bound and a hard limit, each
# is applied on its own and a cell must be inside both. A cell passes on a limit itself.
#
# The CPU and the GPU path differ in the embedding and the clusters (and so in the markers); metrics,
# gates and cell-cycle scores are computed on the CPU in both and are the same.
#
# Template rule: this file holds no dollar sign and no backslash (chr() gives newline and tab).

import os

# the CPU path is taken exactly when the text of ext.use_gpu is "false"; no device is visible then,
# whatever the machine has
USE_GPU = "${task.ext.use_gpu}" != "false"
if not USE_GPU:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""

import sys

for _variable, _folder in (("NUMBA_CACHE_DIR", ".numba"), ("MPLCONFIGDIR", ".mpl"), ("CUPY_CACHE_DIR", ".cupy")):
    os.environ[_variable] = os.path.join(os.getcwd(), _folder)
    os.makedirs(os.environ[_variable], exist_ok=True)
for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_variable] = "1"

SAMPLE = "${meta.id}"
if USE_GPU:
    import cupy

    try:
        _devices = cupy.cuda.runtime.getDeviceCount()
    except cupy.cuda.runtime.CUDARuntimeError:
        _devices = 0
    if _devices == 0:
        _visible = os.environ.get("CUDA_VISIBLE_DEVICES")
        _shown = "not set" if _visible is None else f"'{_visible}'"
        sys.exit(
            f"SC_QC: sample {SAMPLE}: no GPU is visible to this task (CUDA_VISIBLE_DEVICES is {_shown}); "
            "run it where a GPU is available, or on the CPU with --use_gpu false"
        )

import argparse
import gzip
import importlib.metadata
import io
import json
import platform
import shlex

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

PREFIX = "${prefix}"
PROCESS = "${task.process}"
ARGS_TEXT = r"""${task.ext.args ?: ''}"""
OBJECT = "${sample}"

NL, TAB = chr(10), chr(9)
COUNTS, DENOISED = "raw_counts", "denoised_counts"
CELL_CYCLE_GENES = "/opt/magic/data/cell_cycle/cell_cycle_genes.tsv"
MAD_CONSTANT = 1.0
# hard limits by assay: cells need at least the first two and have at most the percentages; None
# sets no limit
PRESETS = {
    "scrna": {"min_counts": 500, "min_genes": 200, "max_mito": 20.0, "max_ribo": None, "max_hb": 5.0},
    "snrna": {"min_counts": 500, "min_genes": 200, "max_mito": 2.0, "max_ribo": 2.0, "max_hb": 2.0},
}
# gate: metric, side, column of its MAD bound (None: no MAD bound), hard limit (None: none)
GATES = {
    "low_counts": ("n_counts", "lower", "log1p_n_counts", "min_counts"),
    "high_counts": ("n_counts", "upper", "log1p_n_counts", None),
    "low_genes": ("n_genes", "lower", "log1p_n_genes", "min_genes"),
    "high_genes": ("n_genes", "upper", "log1p_n_genes", None),
    "high_mito": ("pct_counts_mito", "upper", "pct_counts_mito", "max_mito"),
    "high_ribo": ("pct_counts_ribo", "upper", None, "max_ribo"),
    "high_hb": ("pct_counts_hb", "upper", None, "max_hb"),
}
# a called cell without any denoised count
EMPTIED = "ambient_emptied"
ALL_GATES = [EMPTIED, *GATES]
FLAGGED_GENES = {"mito": "is_mito", "ribo": "is_ribo", "hb": "is_hb", "malat1": "is_malat1"}
METRICS = [
    "n_counts", "log1p_n_counts", "n_genes", "log1p_n_genes", "pct_counts_mito", "pct_counts_ribo", "pct_counts_hb",
    "pct_counts_malat1", "pct_counts_intronic", "pct_counts_exogenous", "n_counts_denoised", "S_score", "G2M_score", "phase",
]
SUMMARISED = [m for m in METRICS if m != "phase" and not m.startswith("log1p")]
IDENTITY = ["barcode", "sample", "capture_id", "pool_id"]
DOUBLETS = [
    "scdblfinder_score", "scdblfinder_call", "doubletdetection_score", "doubletdetection_call", "solo_or_scrublet_score",
    "solo_or_scrublet_call", "third_caller", "doublet_votes", "doublet_consensus",
]
# the expression bins scanpy's score_genes takes its control genes from
BINS = 25
# fewer cells than this get no embedding
EMBEDDING_MIN_CELLS = 30
TABLE_PCS = 10
MARKER_COLUMNS = ["cluster", "rank", "gene_id", "gene_symbol", "score", "log2_fold_change", "pval", "pval_adj", "pct_in", "pct_out"]


class InputError(Exception):
    pass


# -------------------------------------------------------------------------------- options
def number(kind, low, high, text):
    def convert(value):
        try:
            result = kind(value)
        except ValueError:
            result = None
        if result is None or not low <= result <= high:
            raise argparse.ArgumentTypeError(f"{text}; got '{value}'")
        return result

    return convert


def parse_options():
    parser = argparse.ArgumentParser(prog="SC_QC", add_help=False, allow_abbrev=False)
    most = sys.float_info.max
    count = number(int, 0, most, "a whole number of 0 or more is expected")
    whole = number(int, 1, most, "a whole number above 0 is expected")
    percentage = number(float, 0, 100, "a percentage from 0 to 100 is expected")
    positive = number(float, 1e-9, most, "a number above 0 is expected")
    parser.add_argument("--assay_type", choices=tuple(PRESETS), default="scrna")
    parser.add_argument("--qc_nmads", type=positive, default=5.0)
    parser.add_argument("--qc_min_counts", type=count)
    parser.add_argument("--qc_min_genes", type=count)
    parser.add_argument("--qc_max_mito", type=percentage)
    parser.add_argument("--qc_max_ribo", type=percentage)
    parser.add_argument("--qc_max_hb", type=percentage)
    parser.add_argument("--doublet_action", choices=("filter", "flag"), default="filter")
    parser.add_argument("--min_cells_per_sample", type=whole, default=50)
    parser.add_argument("--seed", type=number(int, 0, 2**31 - 1, "a whole number from 0 to 2147483647 is expected"), default=42)
    parser.add_argument("--exclude_exogenous_hvg", choices=("true", "false"), default="true")
    parser.add_argument("--embedding_genes", type=whole, default=2000)
    parser.add_argument("--embedding_pcs", type=number(int, 2, most, "a whole number above 1 is expected"), default=30)
    parser.add_argument("--embedding_neighbors", type=number(int, 2, most, "a whole number above 1 is expected"), default=15)
    parser.add_argument("--embedding_resolution", type=positive, default=1.0)
    parser.add_argument("--markers_per_cluster", type=whole, default=10)
    return parser.parse_args(shlex.split(ARGS_TEXT))


# -------------------------------------------------------------------------------- the object
def read_sample():
    try:
        adata = anndata.read_h5ad(OBJECT)
    except Exception as error:
        raise InputError(f"the sample object ({OBJECT}) cannot be read as .h5ad: {error}") from error
    facts = adata.uns.get("magic", {})
    if facts.get("object") != "sample":
        raise InputError(f"the object ({OBJECT}) is not an object of sc/samples")
    if facts["sample"] != SAMPLE:
        raise InputError(f"the object ({OBJECT}) belongs to the sample {facts['sample']}")
    return adata, facts


def row_sums(matrix):
    return np.asarray(matrix.sum(axis=1), dtype=np.float64).ravel()


def percent(part, total):
    """100 * part / total, null where the total is 0."""
    result = np.full(total.shape, np.nan)
    np.divide(100.0 * part, total, out=result, where=total > 0)
    return result


# ---------------------------------------------------------------------------------- metrics
def intronic_share(layers, counts, total):
    """The percentage of intronic counts per cell, and where it comes from."""
    if "spliced" in layers and "unspliced" in layers:
        spliced, unspliced = row_sums(layers["spliced"]), row_sums(layers["unspliced"])
        return percent(unspliced, spliced + unspliced), "splice_layers"
    if "exonic_counts" in layers:
        beyond = (counts.astype(np.int64) - sp.csr_matrix(layers["exonic_counts"]).astype(np.int64)).tocsr()
        beyond.data = beyond.data.clip(min=0)
        return percent(row_sums(beyond), total), "exonic_counts"
    return np.full(total.shape, np.nan), "none"


def count_metrics(adata):
    counts = sp.csr_matrix(adata.layers[COUNTS])
    total = row_sums(counts)
    metrics = pd.DataFrame(index=adata.obs_names)
    metrics["n_counts"] = total.astype(np.int64)
    metrics["log1p_n_counts"] = np.log1p(total)
    metrics["n_genes"] = np.asarray((counts > 0).sum(axis=1), dtype=np.int64).ravel()
    metrics["log1p_n_genes"] = np.log1p(metrics["n_genes"].to_numpy())
    for name, flag in FLAGGED_GENES.items():
        genes = adata.var[flag]
        # without name rules for the species the flag, and with it the percentage, is unknown
        known = genes.notna().any()
        mask = genes.astype("boolean").fillna(False).to_numpy(dtype=bool)
        metrics[f"pct_counts_{name}"] = percent(row_sums(counts[:, mask]), total) if known else np.nan
    metrics["pct_counts_intronic"], source = intronic_share(adata.layers, counts, total)
    exogenous = adata.var["is_exogenous"].to_numpy(dtype=bool)
    metrics["pct_counts_exogenous"] = percent(row_sums(counts[:, exogenous]), total) if exogenous.any() else np.nan
    metrics["n_counts_denoised"] = row_sums(adata.layers[DENOISED]) if DENOISED in adata.layers else np.nan
    return metrics, source


def fewest_controls(normalised, genes):
    """The fewest genes outside the lists in an expression bin that holds a gene of a list. The bins are
    those of scanpy's score_genes: genes by their mean, about one twenty-fourth of them in a bin."""
    mean = pd.Series(np.asarray(normalised.X.mean(axis=0), dtype=np.float64).ravel(), index=normalised.var_names)
    size = int(np.round(len(mean) / (BINS - 1)))
    if size == 0:
        return 0
    bins = mean.rank(method="min") // size
    listed = bins.index.isin(genes["S"] + genes["G2M"])
    return int(bins[~listed].value_counts().reindex(bins[listed].unique(), fill_value=0).min())


def cell_cycle(normalised, symbols, species, seed, warnings):
    """S and G2M scores and the phase by scanpy's score_genes_cell_cycle, and what they are based on.
    scanpy takes as many control genes per expression bin as the shorter list has genes, or all that the
    bin has: the bin of the highest means may hold two genes of a whole transcriptome. A bin without
    any gene outside the lists gives no control, and the matrix then gets no scores."""
    facts = {"scored": False, "s_genes_found": None, "g2m_genes_found": None, "control_genes_per_bin": None, "fewest_genes_in_a_bin": None}
    none = pd.DataFrame({"S_score": np.nan, "G2M_score": np.nan, "phase": None}, index=normalised.obs_names)
    lists = pd.read_csv(CELL_CYCLE_GENES, sep=TAB)
    lists = lists[lists["species"] == species]
    if lists.empty:
        warnings.append(f"cell_cycle_not_scored:species_{species}")
        return none, facts
    genes = {phase: list(normalised.var_names[symbols.isin(lists.loc[lists["phase"] == phase, "gene"])]) for phase in ("S", "G2M")}
    facts.update(s_genes_found=len(genes["S"]), g2m_genes_found=len(genes["G2M"]))
    if normalised.n_obs == 0:
        return none, facts
    for phase, found in genes.items():
        if not found:
            warnings.append(f"cell_cycle_not_scored:no_{phase.lower()}_genes")
            return none, facts
    controls, fewest = min(len(found) for found in genes.values()), fewest_controls(normalised, genes)
    facts.update(control_genes_per_bin=controls, fewest_genes_in_a_bin=fewest)
    if fewest == 0:
        warnings.append("cell_cycle_not_scored:too_few_control_genes")
        return none, facts
    try:
        sc.tl.score_genes_cell_cycle(normalised, s_genes=genes["S"], g2m_genes=genes["G2M"], random_state=seed, use_raw=False)
    except RuntimeError as error:
        # scanpy draws from a bin with the listed genes in it and drops them afterwards: with a list of
        # one or two genes nothing may be left
        if "No control genes found" not in str(error):
            raise
        warnings.append("cell_cycle_not_scored:too_few_control_genes")
        return none, facts
    facts["scored"] = True
    return pd.DataFrame({name: normalised.obs.pop(name) for name in ("S_score", "G2M_score", "phase")}), facts


# ------------------------------------------------------------------------------------ gates
def hard_limit(name, options):
    if name is None:
        return None, None
    given = getattr(options, f"qc_{name}")
    if given is not None:
        return given, "option"
    preset = PRESETS[options.assay_type][name]
    return preset, None if preset is None else "preset"


def median_and_mad(values):
    values = values[np.isfinite(values)]
    if not values.size:
        return None, None
    middle = np.median(values)
    # the metrics have 6 decimals: the digits beyond are arithmetic noise
    return round(float(middle), 7), round(float(MAD_CONSTANT * np.median(np.abs(values - middle))), 7)


def apply_gates(cells, emptied, options, warnings):
    """One flag per gate, true for a cell that fails it, and the thresholds as applied."""
    fails = pd.DataFrame(index=cells.index)
    fails[EMPTIED] = emptied
    spread = {column: median_and_mad(cells[column].to_numpy(dtype=float)) for column in ("log1p_n_counts", "log1p_n_genes", "pct_counts_mito")}
    # with a MAD of 0 every cell off the median would fail: more than half of the cells are equal
    # (nuclei without a mitochondrial count, for example), and the MAD says nothing about the others
    flat = [column for column, (_, mad) in spread.items() if mad == 0]
    warnings.extend(f"mad_is_zero:{column}" for column in flat)
    thresholds = {}
    for gate, (metric, side, mad_column, hard_name) in GATES.items():
        lower = side == "lower"
        values = cells[metric].to_numpy(dtype=float)
        hard, hard_from = hard_limit(hard_name, options)
        failing = np.zeros(len(cells), dtype=bool)
        bound = None
        # a comparison with a null metric is false: it fails no gate
        if hard is not None:
            failing |= values < hard if lower else values > hard
        middle, mad = spread.get(mad_column, (None, None))
        if mad:
            limit = round(middle - options.qc_nmads * mad if lower else middle + options.qc_nmads * mad, 7)
            measured = cells[mad_column].to_numpy(dtype=float)
            failing |= measured < limit if lower else measured > limit
            bound = max(0.0, float(np.expm1(limit))) if mad_column.startswith("log1p") else limit
        known = [(value, origin) for value, origin in ((hard, hard_from), (bound, "mad")) if value is not None]
        if not np.isfinite(values).any():
            # nothing was measured, so nothing was applied
            known = []
        # the stricter of the two; the hard limit when they are equal
        applied, applied_from = (max if lower else min)(known, key=lambda item: item[0]) if known else (None, None)
        fails[gate] = failing
        thresholds[gate] = {
            "metric": metric,
            "side": side,
            "hard": hard,
            "hard_from": hard_from,
            "mad": None if bound is None else round(bound, 6),
            "applied": None if applied is None else round(applied, 6),
            "applied_from": applied_from,
            "cells_failing": int(failing.sum()),
        }
    spread = {column: {"median": middle, "mad": mad} for column, (middle, mad) in spread.items()}
    return fails, thresholds, spread


# -------------------------------------------------------------------------------- embedding
def embed_cpu(work, pcs, neighbours, options):
    if options.embedding_genes < work.n_vars:
        sc.pp.highly_variable_genes(work, n_top_genes=options.embedding_genes, flavor="seurat")
    sc.pp.pca(work, n_comps=pcs, random_state=options.seed)
    sc.pp.neighbors(work, n_neighbors=neighbours, use_rep="X_pca", random_state=options.seed)
    sc.tl.umap(work, random_state=options.seed)
    sc.tl.leiden(
        work, resolution=options.embedding_resolution, flavor="igraph", n_iterations=2, directed=False, random_state=options.seed
    )
    return work.obsm["X_pca"], work.obsm["X_umap"], work.obs["leiden"]


def embed_gpu(work, pcs, neighbours, options):
    import rapids_singlecell as rsc

    work.X = work.X.astype(np.float64)
    rsc.get.anndata_to_GPU(work)
    if options.embedding_genes < work.n_vars:
        rsc.pp.highly_variable_genes(work, n_top_genes=options.embedding_genes, flavor="seurat")
    rsc.pp.pca(work, n_comps=pcs, rng=options.seed, dtype="float64")
    # sums on a GPU differ in the last digits from run to run, and a UMAP made of them visibly: the
    # components are rounded far above that noise, and one seed gives one embedding
    work.obsm["X_pca"] = as_numpy(work.obsm["X_pca"]).round(4).astype(np.float32)
    rsc.pp.neighbors(work, n_neighbors=neighbours, use_rep="X_pca", rng=options.seed)
    rsc.tl.umap(work, rng=options.seed)
    rsc.tl.leiden(work, resolution=options.embedding_resolution, rng=options.seed)
    return work.obsm["X_pca"], work.obsm["X_umap"], work.obs["leiden"]


def as_numpy(values):
    return values.get() if hasattr(values, "get") and not isinstance(values, np.ndarray) else np.asarray(values)


def embedding(normalised, options, warnings):
    """Coordinates and cluster of every called cell from the genes of the given object, and the facts of
    the summary."""
    columns = ["leiden", "UMAP_1", "UMAP_2"] + [f"PC_{i + 1}" for i in range(TABLE_PCS)]
    table = pd.DataFrame(np.nan, index=normalised.obs_names, columns=columns).astype({"leiden": object})
    facts = {"computed": False, "genes": None, "pcs": None, "neighbors": None, "resolution": options.embedding_resolution, "clusters": None}
    detected = np.asarray((normalised.X > 0).sum(axis=0)).ravel() > 0
    if normalised.n_obs < EMBEDDING_MIN_CELLS or detected.sum() < 2:
        if normalised.n_obs:
            warnings.append("embedding_not_computed:" + ("too_few_cells" if normalised.n_obs < EMBEDDING_MIN_CELLS else "too_few_genes"))
        return table, facts
    work = anndata.AnnData(X=normalised.X[:, detected].copy(), obs=pd.DataFrame(index=normalised.obs_names))
    genes = min(options.embedding_genes, work.n_vars)
    pcs = min(options.embedding_pcs, genes - 1, work.n_obs - 1)
    neighbours = min(options.embedding_neighbors, work.n_obs - 1)
    x_pca, x_umap, clusters = (embed_gpu if USE_GPU else embed_cpu)(work, pcs, neighbours, options)
    x_pca, x_umap = as_numpy(x_pca), as_numpy(x_umap)
    if not (np.isfinite(x_pca).all() and np.isfinite(x_umap).all()):
        raise RuntimeError("the embedding holds values that are not finite")
    shown = min(TABLE_PCS, pcs)
    table[columns[1:3]] = x_umap
    table[columns[3:3 + shown]] = x_pca[:, :shown]
    table["leiden"] = clusters.astype(str).to_numpy()
    facts.update(computed=True, genes=int(genes), pcs=int(pcs), neighbors=int(neighbours), clusters=int(table["leiden"].nunique()))
    return table, facts


def top_markers(normalised, clusters, symbols, options):
    """The genes with the highest Wilcoxon score of each cluster against all other cells."""
    sizes = clusters.value_counts()
    # a cluster of one cell cannot be tested
    groups = sorted((c for c in sizes.index if sizes[c] > 1), key=int)
    if len(sizes) < 2 or not groups:
        return pd.DataFrame(columns=MARKER_COLUMNS)
    normalised.obs["leiden"] = pd.Categorical(clusters)
    sc.tl.rank_genes_groups(
        normalised, "leiden", groups=groups, reference="rest", method="wilcoxon", n_genes=options.markers_per_cluster, pts=True, use_raw=False
    )
    frames = []
    for group in groups:
        found = sc.get.rank_genes_groups_df(normalised, group=group).rename(columns={
            "names": "gene_id", "scores": "score", "logfoldchanges": "log2_fold_change", "pvals": "pval", "pvals_adj": "pval_adj",
            "pct_nz_group": "pct_in", "pct_nz_reference": "pct_out",
        })
        found["cluster"], found["rank"] = group, range(1, len(found) + 1)
        found["gene_symbol"] = symbols.loc[found["gene_id"]].to_numpy()
        frames.append(found[MARKER_COLUMNS])
    return pd.concat(frames)


# ---------------------------------------------------------------------------------- summary
def capture_facts(record):
    """What the ambient and the doublet step said about a capture of the sample."""
    ambient, doublets = record["ambient"], record["doublets"]
    facts = {"capture_id": record["capture_id"], "pool_id": record["pool_id"], "called_cells": record["called_cells"], "ambient": None, "doublets": None}
    if ambient is not None:
        keys = (
            "method", "skipped", "skip_reason", "is_integer", "counts_before", "counts_after", "fraction_removed",
            "fraction_removed_per_cell", "warnings",
        )
        facts["ambient"] = {key: ambient.get(key) for key in keys}
    if doublets is not None:
        consensus = doublets["consensus"] or {}
        facts["doublets"] = {
            "cells": doublets["cells"],
            "third_caller": doublets["third_caller"],
            "solo_min_cells": doublets["solo_min_cells"],
            "device": doublets["device"],
            "expected_rate": doublets["expected_rate"],
            "callers": {
                name: {"ran": not caller["skipped"], **{key: caller[key] for key in ("skip_reason", "doublets", "doublet_rate", "cells_not_scored")}}
                for name, caller in doublets["callers"].items()
            },
            "callers_that_ran": consensus.get("callers_that_ran"),
            "consensus_doublets": consensus.get("doublets"),
            "consensus_rate": consensus.get("doublet_rate"),
            "warnings": doublets["warnings"],
        }
    return facts


def attrition(fails, doublet_removed):
    """The cells left after each gate in turn, and after the doublets."""
    left = np.ones(len(fails), dtype=bool)
    steps = [{"step": "called_cells", "cells": int(left.sum()), "removed": 0}]
    for step, removed in [(gate, fails[gate].to_numpy()) for gate in ALL_GATES] + [("doublet_consensus", doublet_removed)]:
        before = int(left.sum())
        left &= ~removed
        steps.append({"step": step, "cells": int(left.sum()), "removed": before - int(left.sum())})
    return steps


def medians(cells):
    """The median of every metric over the cells that have it."""
    return {m: None if cells[m].isna().all() else round(float(cells[m].median()), 6) for m in SUMMARISED}


def text_columns(table):
    """Booleans as true and false, as in the tables of the doublet calls."""
    table = table.copy()
    for column in table.columns:
        if table[column].dtype == bool:
            table[column] = np.where(table[column], "true", "false")
    return table


def write_table(table, path):
    """Tab-separated, empty for null; a .gz without a time stamp, so that equal tables are equal files."""
    text = io.StringIO()
    text_columns(table).to_csv(text, sep=TAB, index=False, lineterminator=NL)
    data = text.getvalue().encode("utf-8")
    with open(path, "wb") as handle:
        if path.endswith(".gz"):
            with gzip.GzipFile(filename="", mode="wb", fileobj=handle, mtime=0) as packed:
                packed.write(data)
        else:
            handle.write(data)


# ------------------------------------------------------------------------------------ main
def main():
    options = parse_options()
    adata, facts = read_sample()
    records = json.loads(facts["captures"])
    species = facts["species"]
    print(f"SC_QC: {adata.n_obs} called cells on the {'GPU' if USE_GPU else 'CPU'}; CUDA_VISIBLE_DEVICES is {os.environ.get('CUDA_VISIBLE_DEVICES')!r}")

    # the warnings of the captures first, each code once
    warnings = [code for record in records for part in ("ambient", "doublets") if record[part] for code in record[part]["warnings"]]
    if not adata.n_obs:
        warnings.append("no_called_cells")
    elif not facts["doublet_calls_attached"]:
        warnings.append("doublets_not_called")

    symbols = adata.var["gene_symbol"].astype(str)
    normalised = anndata.AnnData(
        X=sp.csr_matrix(adata.layers[COUNTS], dtype=np.float32), obs=pd.DataFrame(index=adata.obs_names), var=pd.DataFrame(index=adata.var_names)
    )
    metrics, intronic_from = count_metrics(adata)
    if adata.n_obs:
        sc.pp.normalize_total(normalised, target_sum=1e4)
        sc.pp.log1p(normalised)
    scores, cycle = cell_cycle(normalised, symbols, species, options.seed, warnings)
    cells = pd.concat([metrics, scores], axis=1)[METRICS]
    # the gates see the numbers of the table
    numeric = [m for m in METRICS if cells[m].dtype.kind == "f"]
    cells[numeric] = cells[numeric].round(6)

    # null without denoised counts, and then equal to nothing
    emptied = (metrics["n_counts_denoised"] == 0).to_numpy(dtype=bool)
    fails, thresholds, spread = apply_gates(cells, emptied, options, warnings)
    qc_pass = ~fails.any(axis=1).to_numpy(dtype=bool)
    consensus = adata.obs["doublet_consensus"].to_numpy(dtype=bool)
    removed = consensus if options.doublet_action == "filter" else np.zeros(adata.n_obs, dtype=bool)
    keep = qc_pass & ~removed

    failed = fails[ALL_GATES].to_numpy(dtype=bool)
    table = pd.concat([adata.obs[IDENTITY], cells, fails[ALL_GATES].add_prefix("fails_")], axis=1)
    table["qc_pass"] = qc_pass
    table["qc_fail_reasons"] = [",".join(gate for gate, bad in zip(ALL_GATES, row) if bad) for row in failed]
    table = pd.concat([table, adata.obs[DOUBLETS]], axis=1)
    table["keep"] = keep
    table.insert(0, "cell_id", table.index)
    write_table(table, f"{PREFIX}.qc.tsv.gz")

    # a transgene marks the cells that carry it, not their type: it takes no part in the clusters
    exogenous = adata.var["is_exogenous"].to_numpy(dtype=bool)
    left_out = exogenous if options.exclude_exogenous_hvg == "true" else np.zeros(adata.n_vars, dtype=bool)
    clustered = normalised[:, ~left_out].copy()
    coordinates, embedded = embedding(clustered, options, warnings)
    embedded = {**embedded, "exogenous_excluded": options.exclude_exogenous_hvg == "true", "exogenous_features_left_out": int(left_out.sum())}
    markers = top_markers(clustered, coordinates["leiden"].dropna(), symbols, options)
    coordinates.insert(0, "cell_id", coordinates.index)
    write_table(coordinates.round(4), f"{PREFIX}.embedding.tsv.gz")
    numbers = [c for c in MARKER_COLUMNS if c not in ("cluster", "rank", "gene_id", "gene_symbol")]
    markers[numbers] = markers[numbers].map(lambda value: f"{value:.6g}")
    write_table(markers, f"{PREFIX}.markers.tsv")

    warnings = list(dict.fromkeys(warnings))
    kept = int(keep.sum())
    enough = kept >= options.min_cells_per_sample
    summary = {
        "sample": SAMPLE,
        "status": "ok" if enough else "dropped",
        "status_reason": None if enough else "too_few_cells",
        "seed": options.seed,
        "device": "gpu" if USE_GPU else "cpu",
        "species": species,
        "assay_type": options.assay_type,
        "doublet_action": options.doublet_action,
        "min_cells_per_sample": options.min_cells_per_sample,
        "counts_layer_for_de": facts["counts_layer_for_de"],
        "denoised_counts_from": facts["denoised_counts_from"],
        "cells": {
            "called": adata.n_obs,
            "ambient_emptied": int(fails[EMPTIED].sum()),
            "qc_pass": int(qc_pass.sum()),
            "consensus_doublets": int(consensus.sum()),
            "consensus_doublets_passing_qc": int((consensus & qc_pass).sum()),
            "kept": kept,
        },
        "attrition": attrition(fails, removed),
        "medians": {"called": medians(cells), "kept": medians(cells[keep])},
        "qc_nmads": options.qc_nmads,
        "mad_constant": MAD_CONSTANT,
        "median_and_mad": spread,
        "thresholds": thresholds,
        "intronic_from": intronic_from,
        "cell_cycle": {**cycle, "phases": {p: int((cells["phase"] == p).sum()) for p in ("G1", "S", "G2M")} if cycle["scored"] else None},
        "embedding": embedded,
        "captures": [capture_facts(record) for record in records],
        "warnings": warnings,
    }
    with open(f"{PREFIX}.qc_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, allow_nan=False)
        handle.write(NL)
    for code in warnings:
        print(f"SC_QC WARNING: sample {SAMPLE}: {code}", file=sys.stderr)
    print(f"SC_QC: {kept} of {adata.n_obs} cells are kept; status {summary['status']}")

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write(f'"{PROCESS}":{NL}    python: {platform.python_version()}{NL}')
        for tool, package in (
            ("scanpy", "scanpy"), ("rapids-singlecell", "rapids-singlecell-cu12"), ("anndata", "anndata"), ("numpy", "numpy"), ("pandas", "pandas"),
        ):
            handle.write(f"    {tool}: {importlib.metadata.version(package)}{NL}")


if __name__ == "__main__":
    try:
        main()
    except InputError as problem:
        sys.exit(f"SC_QC: sample {SAMPLE}: {problem}")
    except Exception as problem:
        # RMM and the RAPIDS libraries say out_of_memory; a MemoryError of the host does not
        if USE_GPU and (isinstance(problem, cupy.cuda.memory.OutOfMemoryError) or "out_of_memory" in str(problem)):
            sys.exit(
                f"SC_QC: sample {SAMPLE}: the GPU ran out of memory; use a GPU with more free memory, "
                "or run on the CPU with --use_gpu false"
            )
        raise
