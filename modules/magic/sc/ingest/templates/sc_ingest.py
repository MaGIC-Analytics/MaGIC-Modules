#!/usr/bin/env python3
# SC_INGEST (magic): one capture's counts, as Cell Ranger, STARsolo or a delivery gives them,
# become the per-capture objects every later step reads: <prefix>.filtered.h5ad (the called
# cells), <prefix>.unfiltered.h5ad (every barcode with a count, when the source has them all),
# <prefix>.metrics.json and <prefix>.ingest_summary.tsv.
#
# The objects hold the RNA features only, in the source's order: X and layers["raw_counts"]
# are the integer counts (CSR, int32); STARsolo adds layers["exonic_counts"] (its Gene
# feature) and the three Velocyto layers, a delivered velocity matrix the latter. obs is
# indexed by the barcode as the source writes it. var_names is the gene ID without its
# version; the gene table, when given, is left-joined onto the source's features by that ID.
# Other feature types are counted in metrics.json and left out of the RNA object. Both objects
# are written with gzip compression.
#
# Options (ext.args): --source (cellranger, starsolo, 10x_h5, 10x_mtx, h5ad, counts_tsv),
# --species (human, mouse, other), --chemistry (the declared chemistry; default unknown),
# --min-valid-barcodes (starsolo only: the lowest fraction of reads with a barcode of the
# whitelist, 0 to 1; default 0.5, 0 turns the check off; the task ends with status 65 below it).
#
# Template rule: this file holds no dollar sign and no backslash (chr() gives tab and newline).

import os
import sys

# writable cache folders in the task directory: the image sets none, and numba (through
# anndata's imports), Matplotlib and CuPy otherwise try the home folder
for _variable, _folder in (("NUMBA_CACHE_DIR", ".numba"), ("MPLCONFIGDIR", ".mpl"), ("CUPY_CACHE_DIR", ".cupy")):
    os.environ[_variable] = os.path.join(os.getcwd(), _folder)
    os.makedirs(os.environ[_variable], exist_ok=True)

import argparse
import collections
import gzip
import hashlib
import importlib.metadata
import json
import math
import platform
import re
import shlex

import anndata
import h5py
import numpy as np
import pandas as pd
import scipy
import scipy.io
import scipy.sparse as sp

CAPTURE = "${meta.id}"
PREFIX = "${prefix}"
PROCESS = "${task.process}"
ARGS_TEXT = r"""${task.ext.args ?: ''}"""
MATRIX = "${matrix}"
RAW = "${raw_matrix}"
VELOCITY = "${velocity_matrix}"
SOURCE_METRICS = "${source_metrics}"
GENES = "${genes}"
EXOGENOUS = "${exogenous_features}"
NAME_RULES = "${name_rules}"

TAB = chr(9)
NL = chr(10)
CR = chr(13)
GEX = "Gene Expression"
INT32_MAX = 2147483647

SOURCES = ("cellranger", "starsolo", "10x_h5", "10x_mtx", "h5ad", "counts_tsv")
# sources the option list keeps a place for; their readers are not written yet
LATER_SOURCES = ("parse_dge", "splitpipe")
CHEMISTRIES = (
    "auto", "unknown", "10x_3p", "10x_5p", "10x_3p_v2", "10x_3p_v3", "10x_3p_v4", "10x_5p_v2",
    "10x_5p_v3", "10x_flex", "parse_v1", "parse_v2", "parse_v3", "parse_v4",
)
SPECIES = ("human", "mouse", "other")
FLAGS = ("is_mito", "is_ribo", "is_hb", "is_malat1")
TABLE_COLUMNS = (
    "gene_id_versioned", "gene_id", "gene_symbol", "gene_type", "chromosome", "start", "end",
    "strand", "is_exogenous",
)
# column names that say what the first columns of a table or an .h5ad var hold
ID_NAMES = ("gene_id", "gene_ids", "feature_id", "ensembl_id", "id")
SYMBOL_NAMES = ("gene_symbol", "gene_symbols", "gene_name", "feature_name", "symbol", "name")
TYPE_NAMES = ("feature_type", "feature_types")
STARSOLO_COUNTS = "GeneFull_Ex50pAS"
VELOCYTO_LAYERS = ("spliced", "unspliced", "ambiguous")


class InputError(Exception):
    def __init__(self, text, status=1):
        super().__init__(text)
        self.status = status


def fail(text, status=1):
    raise InputError(text, status)


def listed(items, limit=5):
    items = [str(item) for item in items]
    if len(items) <= limit:
        return ", ".join(items)
    return ", ".join(items[:limit]) + f" and {len(items) - limit} more"


def plural(count, word, many=None):
    return f"{count} {word}" if count == 1 else f"{count} {many or word + 's'}"


def name_of(path):
    return os.path.basename(path.rstrip("/"))


# ------------------------------------------------------------------------------- gene IDs
def unversioned(gene_id):
    """An Ensembl or GENCODE gene ID without its version (and without a _PAR_Y suffix), as the
    gene table writes it; any other ID is returned as it is."""
    head, dot, tail = gene_id.partition(".")
    if dot and head.startswith("ENS") and len(head) >= 15 and head[-11:].isdigit() and tail[:1].isdigit():
        return head
    return gene_id


def looks_like_ensembl_gene(key):
    head = unversioned(key)
    letters = head[3:-11]
    return (
        head.startswith("ENS") and len(head) >= 15 and head[-11:].isdigit()
        and letters.isalpha() and letters.isupper() and letters.endswith("G")
    )


# ---------------------------------------------------------------------------- text files
def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def read_lines(path, label):
    try:
        with open_text(path) as handle:
            return [line.rstrip(NL).rstrip(CR) for line in handle if line.strip()]
    except (UnicodeDecodeError, OSError, EOFError) as error:
        fail(f"{label} ({name_of(path)}) cannot be read as text: {error}")


def read_id_list(path, label):
    return [line.strip() for line in read_lines(path, label) if not line.strip().startswith("#")]


# --------------------------------------------------------------------------- the counts
class Counts:
    """Cells x features counts of one matrix (CSR, int32) with its barcodes and features.
    ids is None for a matrix that has symbols and no IDs."""

    def __init__(self, matrix, barcodes, ids, names, types, label):
        self.matrix = matrix
        self.barcodes = barcodes
        self.ids = ids
        self.names = names
        self.types = types
        self.label = label
        n_cells, n_features = matrix.shape
        keys = ids if ids is not None else names
        if n_cells != len(barcodes):
            fail(f"{label} has {n_cells} barcode columns but {len(barcodes)} barcodes")
        if n_features != len(keys):
            fail(f"{label} has {n_features} feature rows but {len(keys)} features")
        repeated = [b for b, c in collections.Counter(barcodes).items() if c > 1]
        if repeated:
            fail(f"{label} lists {plural(len(repeated), 'barcode')} more than once: {listed(repeated)}")

    def keys(self):
        return self.ids if self.ids is not None else self.names


def count_problem(data):
    """What keeps an array of values from being counts, or None when they are."""
    if data.size:
        if not np.issubdtype(data.dtype, np.integer):
            if not np.all(np.isfinite(data)):
                return "values that are not finite numbers"
            if np.any(data != np.round(data)):
                return "values that are not whole numbers"
        if data.min() < 0:
            return "negative values"
        if data.max() > INT32_MAX:
            return f"a value above {INT32_MAX}, which a 32-bit count cannot hold"
    return None


def as_counts(matrix, label):
    """CSR with sorted, summed entries and int32 values; stops on values that are not counts."""
    m = sp.csr_matrix(matrix)
    m.sum_duplicates()
    problem = count_problem(m.data)
    if problem:
        fail(f"{label} holds {problem}; counts are expected, not normalised values")
    m.data = m.data.astype(np.int32)
    m.eliminate_zeros()
    m.sort_indices()
    return m


def text_of(value):
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.ndarray) and value.shape == ():
        return text_of(value.item())
    return None if value is None else str(value)


def decoded(values):
    return [text_of(v) for v in values]


# ------------------------------------------------------------------------ 10x HDF5 (.h5)
def read_10x_h5(path, label):
    """A 10x feature-barcode HDF5 file: the /matrix layout of Cell Ranger 3 and later, or the
    one-genome layout of Cell Ranger 2. Returns the counts and the file's attributes."""
    if os.path.isdir(path):
        fail(f"{label} ({name_of(path)}) is a folder, not a 10x HDF5 file (.h5); an MTX folder is read with --source 10x_mtx")
    if not h5py.is_hdf5(path):
        fail(f"{label} ({name_of(path)}) is not an HDF5 file; a 10x feature-barcode matrix (.h5) is expected")
    with h5py.File(path, "r") as h5:
        attrs = {key: text_of(h5.attrs[key]) for key in ("chemistry_description", "software_version") if key in h5.attrs}
        if "matrix" in h5 and isinstance(h5["matrix"], h5py.Group):
            group = h5["matrix"]
            needed = ("barcodes", "data", "indices", "indptr", "shape", "features")
            missing = [key for key in needed if key not in group]
            if missing:
                fail(f"{label} ({name_of(path)}) has a /matrix group without {listed(missing)}; it is not a complete 10x matrix")
            features = group["features"]
            if "id" not in features:
                fail(f"{label} ({name_of(path)}) has no /matrix/features/id")
            ids = decoded(features["id"][:])
            names = decoded(features["name"][:]) if "name" in features else list(ids)
            types = decoded(features["feature_type"][:]) if "feature_type" in features else [GEX] * len(ids)
        else:
            keys = list(h5.keys())
            if {"X", "obs", "var"} <= set(keys):
                fail(f"{label} ({name_of(path)}) is an AnnData file, not a 10x matrix; it is read with --source h5ad")
            legacy = [
                key for key in keys
                if isinstance(h5[key], h5py.Group)
                and {"barcodes", "data", "indices", "indptr", "shape", "genes"} <= set(h5[key].keys())
            ]
            if not legacy:
                fail(
                    f"{label} ({name_of(path)}) is an HDF5 file but not a 10x feature-barcode matrix: "
                    f"it has no /matrix group and no genome group (top level: {listed(keys) or 'empty'})"
                )
            if len(legacy) > 1:
                fail(f"{label} ({name_of(path)}) holds the matrices of {len(legacy)} genomes ({listed(legacy)}); one genome per file is read")
            group = h5[legacy[0]]
            ids = decoded(group["genes"][:])
            names = decoded(group["gene_names"][:]) if "gene_names" in group else list(ids)
            types = [GEX] * len(ids)
        shape = tuple(int(x) for x in group["shape"][:])
        barcodes = decoded(group["barcodes"][:])
        try:
            matrix = sp.csc_matrix((group["data"][:], group["indices"][:], group["indptr"][:]), shape=shape)
        except ValueError as error:
            fail(f"{label} ({name_of(path)}) has an inconsistent sparse matrix: {error}")
    counts = Counts(as_counts(matrix.T, label), barcodes, ids, names, types, label)
    return counts, attrs


# ---------------------------------------------------------------------------- MTX folders
def gz_or_plain(folder, base, label):
    """The file base or base.gz in folder (None when neither exists; stop when both do)."""
    plain = os.path.join(folder, base)
    zipped = plain + ".gz"
    if os.path.exists(plain) and os.path.exists(zipped):
        fail(f"{label} holds both {base} and {base}.gz; it must hold one of them")
    if os.path.exists(zipped):
        return zipped
    if os.path.exists(plain):
        return plain
    return None


def find_trio(folder, label):
    """matrix, barcodes and features files of the one MTX set in folder, with any prefix."""
    if not os.path.isdir(folder):
        fail(f"{label} ({name_of(folder)}) is a file, not an MTX folder; a folder with matrix.mtx, barcodes.tsv and features.tsv is expected")
    names = sorted(os.listdir(folder))
    matrices = [n for n in names if n.endswith("matrix.mtx") or n.endswith("matrix.mtx.gz")]
    if not matrices:
        hint = " (all_genes.csv beside it: a Parse DGE folder?)" if "all_genes.csv" in names else ""
        fail(f"{label} ({name_of(folder)}) holds no matrix.mtx or matrix.mtx.gz{hint}")
    prefixes = sorted({n[: n.rindex("matrix.mtx")] for n in matrices})
    if len(prefixes) > 1:
        shown = [p or "(none)" for p in prefixes]
        fail(
            f"{label} ({name_of(folder)}) holds {len(prefixes)} MTX sets (file-name prefixes {listed(shown)}); "
            "an MTX folder must hold exactly one set of matrix.mtx, barcodes.tsv and features.tsv"
        )
    prefix = prefixes[0]
    matrix = gz_or_plain(folder, prefix + "matrix.mtx", label)
    barcodes = gz_or_plain(folder, prefix + "barcodes.tsv", label)
    features = gz_or_plain(folder, prefix + "features.tsv", label)
    genes = gz_or_plain(folder, prefix + "genes.tsv", label)
    if barcodes is None:
        fail(f"{label} ({name_of(folder)}) holds {name_of(matrix)} but no {prefix}barcodes.tsv(.gz)")
    if features and genes:
        fail(f"{label} ({name_of(folder)}) holds both {prefix}features.tsv and {prefix}genes.tsv; it must hold one of them")
    if not (features or genes):
        fail(f"{label} ({name_of(folder)}) holds {name_of(matrix)} but no {prefix}features.tsv(.gz) or {prefix}genes.tsv(.gz)")
    return matrix, barcodes, features or genes


def read_mtx(path, label):
    """Features x barcodes Matrix Market file, returned as barcodes x features CSR."""
    try:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rb") as handle:
            matrix = scipy.io.mmread(handle)
    except Exception as error:  # the reader raises several kinds of error on a damaged file
        fail(f"{label}: {name_of(path)} is not a readable Matrix Market file ({error})")
    return sp.csr_matrix(sp.coo_matrix(matrix).T)


def read_features(path, label):
    """IDs, names and types of a features.tsv (id, name, type) or genes.tsv (id, name) file;
    whether a one-column file holds IDs or symbols is left to the caller."""
    rows = [line.split(TAB) for line in read_lines(path, label)]
    ids = [row[0] for row in rows]
    names = [row[1] if len(row) > 1 and row[1] else row[0] for row in rows]
    types = [row[2] if len(row) > 2 and row[2] else GEX for row in rows]
    one_column = all(len(row) == 1 for row in rows)
    return ids, (None if one_column else names), types


def read_barcodes(path, label):
    return [line.split(TAB)[0] for line in read_lines(path, label)]


def read_mtx_folder(folder, label, table_ids=None):
    matrix_path, barcodes_path, features_path = find_trio(folder, label)
    ids, names, types = read_features(features_path, label)
    if names is None and not keys_are_ids(ids, table_ids):
        ids, names = None, ids
    barcodes = read_barcodes(barcodes_path, label)
    return Counts(as_counts(read_mtx(matrix_path, label), label), barcodes, ids, names, types, label)


def keys_are_ids(keys, table_ids):
    """A one-column feature list holds IDs when every entry is an Ensembl-form gene ID or an ID
    of the gene table; otherwise it holds symbols."""
    if not keys:
        return True
    if all(looks_like_ensembl_gene(k) for k in keys):
        return True
    return bool(table_ids) and all(unversioned(k) in table_ids for k in keys)


# --------------------------------------------------------------------------------- .h5ad
def read_h5ad_counts(path, label, table_ids):
    """The counts of an AnnData file: layers["raw_counts"], else layers["counts"], else X; when
    neither layer exists and X is absent or does not hold counts, raw.X with the features of
    raw.var (the object is often cut to its variable genes while raw holds every gene)."""
    if os.path.isdir(path):
        fail(f"{label} ({name_of(path)}) is a folder, not an .h5ad file")
    if not h5py.is_hdf5(path):
        fail(f"{label} ({name_of(path)}) is not an HDF5 file; an AnnData file (.h5ad) is expected")
    with h5py.File(path, "r") as h5:
        keys = set(h5.keys())
    if "matrix" in keys or not {"obs", "var"} <= keys:
        fail(f"{label} ({name_of(path)}) is not an AnnData file (top level: {listed(sorted(keys)) or 'empty'}); a 10x .h5 is read with --source 10x_h5")
    try:
        adata = anndata.read_h5ad(path)
    except Exception as error:  # anndata raises many kinds of error on a damaged file
        fail(f"{label} ({name_of(path)}) cannot be read as an AnnData file: {error}")
    var = adata.var
    if "raw_counts" in adata.layers:
        where, matrix = 'layers["raw_counts"]', adata.layers["raw_counts"]
    elif "counts" in adata.layers:
        where, matrix = 'layers["counts"]', adata.layers["counts"]
    else:
        where, matrix = "X", adata.X
        problem = "X is absent"
        if matrix is not None:
            problem = count_problem(sp.csr_matrix(matrix).data)
            problem = problem and f"X holds {problem}"
        if problem:
            raw_problem = count_problem(sp.csr_matrix(adata.raw.X).data) if adata.raw is not None else None
            if adata.raw is None or raw_problem:
                fail(
                    f"{label} ({name_of(path)}) holds no counts: it has no layer raw_counts and no layer counts, "
                    f"{problem}, and " + (f"raw.X holds {raw_problem}" if raw_problem else "it has no raw.X")
                )
            where, matrix, var = "raw.X", adata.raw.X, adata.raw.var
    counts = as_counts(matrix, f"{label} ({name_of(path)}, {where})")
    columns = {str(c).lower(): c for c in var.columns}
    index = [str(v) for v in var.index]
    id_column = next((columns[n] for n in ID_NAMES if n in columns), None)
    symbol_column = next((columns[n] for n in SYMBOL_NAMES if n in columns), None)
    type_column = next((columns[n] for n in TYPE_NAMES if n in columns), None)
    if id_column is not None:
        ids = [str(v) for v in var[id_column]]
        names = [str(v) for v in var[symbol_column]] if symbol_column is not None else (index if index != ids else None)
    elif str(var.index.name or "").lower() in ID_NAMES or keys_are_ids(index, table_ids):
        ids = index
        names = [str(v) for v in var[symbol_column]] if symbol_column is not None else None
    else:
        ids = None
        names = index if symbol_column is None or str(var.index.name or "").lower() in SYMBOL_NAMES else [str(v) for v in var[symbol_column]]
    if names is None:
        names = list(ids)
    types = [str(v) for v in var[type_column]] if type_column is not None else [GEX] * len(index)
    dropped = [str(c) for c in adata.obs.columns]
    result = Counts(counts, [str(b) for b in adata.obs_names], ids, names, types, label)
    return result, where, dropped


# ------------------------------------------------------------------------- count tables
def read_counts_table(path, label, table_ids):
    """A feature-by-cell table (.tsv or .csv, gzipped or not): a header with the name of the
    feature column (and of a symbol column, when the second column holds symbols) and the
    barcodes; one row per feature."""
    if os.path.isdir(path):
        fail(f"{label} ({name_of(path)}) is a folder, not a count table")
    if h5py.is_hdf5(path):
        fail(f"{label} ({name_of(path)}) is an HDF5 file, not a text table; a 10x .h5 is read with --source 10x_h5, an AnnData file with --source h5ad")
    lowered = name_of(path).lower()
    stem = lowered[:-3] if lowered.endswith(".gz") else lowered
    try:
        with open_text(path) as handle:
            header = handle.readline().rstrip(NL).rstrip(CR)
            if chr(0) in header:
                raise UnicodeDecodeError("utf-8", b"", 0, 1, "binary content")
    except (UnicodeDecodeError, OSError, EOFError) as error:
        fail(f"{label} ({name_of(path)}) is not a text table: {error}")
    if stem.endswith(".csv"):
        sep = ","
    elif stem.endswith(".tsv") or stem.endswith(".txt"):
        sep = TAB
    else:
        sep = TAB if TAB in header else ","
    columns = [c.strip().strip('"') for c in header.split(sep)]
    first = columns[0].lower()
    second = columns[1].lower() if len(columns) > 1 else ""
    n_keys = 2 if first in ID_NAMES and second in SYMBOL_NAMES else 1
    barcodes = columns[n_keys:]
    if not barcodes:
        fail(f"{label} ({name_of(path)}) has no barcode columns in its header")
    keys, names, blocks = [], [], []
    n_cells = len(barcodes)
    chunk = max(1, 20000000 // n_cells)
    try:
        reader = pd.read_csv(
            path, sep=sep, header=None, skiprows=1, chunksize=chunk,
            dtype={i: str for i in range(n_keys)}, keep_default_na=False, na_values=[""],
        )
        for frame in reader:
            if frame.shape[1] != n_keys + n_cells:
                fail(f"{label} ({name_of(path)}) has rows of {frame.shape[1]} fields under a header of {n_keys + n_cells}")
            keys.extend(str(v) for v in frame.iloc[:, 0])
            if n_keys == 2:
                names.extend(str(v) for v in frame.iloc[:, 1])
            try:
                values = frame.iloc[:, n_keys:].to_numpy(dtype=np.float64)
            except (ValueError, TypeError) as error:
                fail(f"{label} ({name_of(path)}) holds a count that is not a number: {error}")
            if not np.all(np.isfinite(values)):
                fail(f"{label} ({name_of(path)}) holds an empty or non-finite count")
            blocks.append(sp.csr_matrix(values))
    except pd.errors.ParserError as error:
        fail(f"{label} ({name_of(path)}) cannot be read as a table: {error}")
    if not keys:
        fail(f"{label} ({name_of(path)}) holds no feature rows")
    matrix = sp.vstack(blocks).T
    if first in ID_NAMES:
        ids, names = keys, (names or list(keys))
    elif first in SYMBOL_NAMES:
        ids, names = None, keys
    elif keys_are_ids(keys, table_ids):
        ids, names = keys, list(keys)
    else:
        ids, names = None, keys
    counts = Counts(as_counts(matrix, f"{label} ({name_of(path)})"), barcodes, ids, names, [GEX] * len(keys), label)
    return counts


# ----------------------------------------------------------------------------- STARsolo
def solo_folder(path):
    if not os.path.isdir(path):
        fail(f"the STARsolo output ({name_of(path)}) is a file; the Solo.out folder is expected")
    if os.path.isdir(os.path.join(path, STARSOLO_COUNTS)):
        return path
    inner = os.path.join(path, "Solo.out")
    if os.path.isdir(os.path.join(inner, STARSOLO_COUNTS)):
        return inner
    fail(
        f"the STARsolo output ({name_of(path)}) has no {STARSOLO_COUNTS} folder; "
        f"STARsolo must count with --soloFeatures {STARSOLO_COUNTS}"
    )


def read_velocyto_folder(folder, label):
    """spliced, unspliced and ambiguous matrices of one folder (STARsolo's Velocyto/raw, or a
    delivered folder of the same form) with their barcodes and features."""
    found = {layer: gz_or_plain(folder, layer + ".mtx", label) for layer in VELOCYTO_LAYERS}
    if not (found["spliced"] and found["unspliced"]):
        present = sorted(os.listdir(folder))
        fail(
            f"{label} ({name_of(folder)}) holds no spliced.mtx and unspliced.mtx "
            f"(found: {listed(present) or 'nothing'}); one matrix per layer beside barcodes.tsv and features.tsv is expected"
        )
    barcodes_path = gz_or_plain(folder, "barcodes.tsv", label)
    features_path = gz_or_plain(folder, "features.tsv", label) or gz_or_plain(folder, "genes.tsv", label)
    if barcodes_path is None or features_path is None:
        fail(f"{label} ({name_of(folder)}) needs barcodes.tsv and features.tsv beside its matrices")
    ids, names, types = read_features(features_path, label)
    barcodes = read_barcodes(barcodes_path, label)
    layers = {}
    for layer, path in found.items():
        if path is not None:
            layers[layer] = Counts(as_counts(read_mtx(path, f"{label} {layer}"), f"{label} {layer}"), barcodes, ids, names or list(ids), types, f"{label} {layer}")
    return layers


def read_loom(path, label):
    """spliced, unspliced and ambiguous layers of a loom file (genes x cells, dense)."""
    with h5py.File(path, "r") as h5:
        if "layers" not in h5 or "spliced" not in h5["layers"] or "unspliced" not in h5["layers"]:
            fail(f"{label} ({name_of(path)}) is an HDF5 file without the loom layers spliced and unspliced")
        cols = h5["col_attrs"] if "col_attrs" in h5 else {}
        rows = h5["row_attrs"] if "row_attrs" in h5 else {}
        if "CellID" not in cols:
            fail(f"{label} ({name_of(path)}) has no col_attrs/CellID")
        barcodes = decoded(cols["CellID"][:])
        if "Accession" in rows:
            ids = decoded(rows["Accession"][:])
        elif "Gene" in rows:
            ids = decoded(rows["Gene"][:])
        else:
            fail(f"{label} ({name_of(path)}) has no row_attrs/Accession or row_attrs/Gene")
        names = decoded(rows["Gene"][:]) if "Gene" in rows else list(ids)
        layers = {}
        for layer in VELOCYTO_LAYERS:
            if layer not in h5["layers"]:
                continue
            data = h5["layers"][layer]
            blocks = []
            step = max(1, 20000000 // max(1, data.shape[1]))
            for start in range(0, data.shape[0], step):
                blocks.append(sp.csr_matrix(data[start : start + step, :]))
            matrix = sp.vstack(blocks).T if blocks else sp.csr_matrix((len(barcodes), len(ids)))
            layers[layer] = Counts(as_counts(matrix, f"{label} {layer}"), barcodes, ids, names, [GEX] * len(ids), f"{label} {layer}")
    return layers


def summary_csv(path):
    """STARsolo's Summary.csv: the read and mapping figures, then the cell figures."""
    alignment, cells = collections.OrderedDict(), collections.OrderedDict()
    target = alignment
    for line in read_lines(path, "Summary.csv"):
        name, _comma, value = line.rpartition(",")
        if not name:
            continue
        if name == "Estimated Number of Cells":
            target = cells
        target[snake(name)] = number(value)
    return alignment, cells


def snake(name):
    s = "".join(ch if ch.isalnum() else "_" for ch in name.lower())
    while "__" in s:
        s = s.replace("__", "_")
    return s.strip("_")


def finite(text):
    """The number of a text, or None when it is not finite (STAR writes nan, -nan and -inf)."""
    n = float(text)
    return n if math.isfinite(n) else None


def number(value):
    t = value.strip().replace(",", "")
    scale = 1.0
    if t.endswith("%"):
        t, scale = t[:-1], 0.01
    try:
        n = int(t)
        return n if scale == 1.0 else n * scale
    except ValueError:
        pass
    try:
        n = finite(t)
        return None if n is None else n * scale
    except ValueError:
        return value


def check_valid_barcodes(alignment, floor, chemistry):
    """Stop with status 65 when too few reads have a barcode of the whitelist: the declared
    chemistry or the whitelist is wrong. A library without reads has no such figure."""
    valid = alignment.get("reads_with_valid_barcodes")
    if alignment.get("number_of_reads") == 0 or not isinstance(valid, (int, float)):
        return
    if valid < floor:
        fail(
            f"only {100 * valid:.6g}% of the reads have a barcode of the whitelist for the declared chemistry {chemistry} "
            f"(at least {100 * floor:.6g}% expected); check the chemistry column and the whitelist.",
            status=65,
        )


def read_starsolo(path, table_ids, floor, chemistry):
    """The called cells of GeneFull_Ex50pAS/filtered and nothing else; GeneFull_Ex50pAS/raw for
    every barcode; Gene and Velocyto from their raw/ folders, subset to the called barcodes by
    barcode ID. Each feature of Solo.out is cell-filtered on its own, so no other filtered
    folder is read. STARsolo writes no filtered folder when it calls no cell."""
    solo = solo_folder(path)
    counts_dir = os.path.join(solo, STARSOLO_COUNTS)
    if not os.path.isdir(os.path.join(counts_dir, "raw")):
        fail(f"the STARsolo output has no {STARSOLO_COUNTS}/raw folder")
    warnings = []
    summary = gz_or_plain(counts_dir, "Summary.csv", f"Solo.out/{STARSOLO_COUNTS}")
    alignment, cells = summary_csv(summary) if summary else ({}, {})
    if summary:
        # before anything is said about cells: a wrong whitelist gives an empty capture as well
        check_valid_barcodes(alignment, floor, chemistry)
    else:
        warnings.append("starsolo_summary_absent")
    raw = read_mtx_folder(os.path.join(counts_dir, "raw"), f"Solo.out/{STARSOLO_COUNTS}/raw", table_ids)
    filtered_dir = os.path.join(counts_dir, "filtered")
    if os.path.isdir(filtered_dir):
        called = read_mtx_folder(filtered_dir, f"Solo.out/{STARSOLO_COUNTS}/filtered", table_ids)
    else:
        # no cell called; the summary then counts 0 cells, and has no such line when STARsolo
        # ran without a cell filter
        if summary and cells.get("estimated_number_of_cells") != 0:
            found = cells.get("estimated_number_of_cells")
            fail(
                f"the STARsolo output has no {STARSOLO_COUNTS}/filtered folder, but its Summary.csv "
                + (f"counts {found} cells" if found is not None else "has no number of cells, as when STARsolo runs without a cell filter")
            )
        none = sp.csr_matrix((0, len(raw.keys())), dtype=np.int32)
        called = Counts(none, [], raw.ids, raw.names, raw.types, f"Solo.out/{STARSOLO_COUNTS}/raw")
    if called.keys() != raw.keys():
        fail(f"Solo.out/{STARSOLO_COUNTS}: the features of filtered/ and raw/ differ")
    rows = rows_of(raw, called.barcodes, f"Solo.out/{STARSOLO_COUNTS}/raw")
    if (raw.matrix[rows] != called.matrix).nnz:
        fail(f"Solo.out/{STARSOLO_COUNTS}: the filtered matrix is not the raw matrix on its barcodes")
    layers = collections.OrderedDict()
    gene_dir = os.path.join(solo, "Gene", "raw")
    if os.path.isdir(gene_dir):
        gene = read_mtx_folder(gene_dir, "Solo.out/Gene/raw", table_ids)
        same_order(raw, gene, "Gene")
        layers["exonic_counts"] = gene.matrix[rows_of(gene, called.barcodes, "Solo.out/Gene/raw")]
    else:
        warnings.append("starsolo_feature_absent:Gene")
    velo_dir = os.path.join(solo, "Velocyto", "raw")
    if os.path.isdir(velo_dir):
        if gz_or_plain(velo_dir, "matrix.mtx", "Solo.out/Velocyto/raw") and not gz_or_plain(velo_dir, "spliced.mtx", "Solo.out/Velocyto/raw"):
            fail(
                "Solo.out/Velocyto/raw holds one matrix.mtx instead of spliced.mtx, unspliced.mtx and ambiguous.mtx; "
                "this layout of older STAR releases is not read"
            )
        for layer, counts in read_velocyto_folder(velo_dir, "Solo.out/Velocyto/raw").items():
            same_order(raw, counts, "Velocyto")
            layers[layer] = counts.matrix[rows_of(counts, called.barcodes, f"Solo.out/Velocyto/raw {layer}")]
    else:
        warnings.append("starsolo_feature_absent:Velocyto")
    return called, raw, layers, alignment, cells, warnings


def same_order(reference, other, feature):
    if reference.keys() != other.keys():
        a, b = reference.keys(), other.keys()
        if sorted(a) == sorted(b):
            first = next(i for i, (x, y) in enumerate(zip(a, b)) if x != y)
            fail(
                f"Solo.out: the genes of {feature} are in another order than those of {STARSOLO_COUNTS} "
                f"(first difference at row {first + 1}: {b[first]} against {a[first]}); the layers cannot be stacked"
            )
        fail(f"Solo.out: the genes of {feature} differ from those of {STARSOLO_COUNTS} ({len(b)} against {len(a)})")


def rows_of(counts, barcodes, label):
    """Row numbers of the given barcodes in counts, matched by barcode ID."""
    index = {b: i for i, b in enumerate(counts.barcodes)}
    missing = [b for b in barcodes if b not in index]
    if missing:
        fail(f"{label} does not hold {plural(len(missing), 'called barcode')}: {listed(missing)}")
    return np.fromiter((index[b] for b in barcodes), dtype=np.int64, count=len(barcodes))


def bare_velocity_barcode(barcode):
    """A barcode without what velocyto adds: a prefix up to the first colon, one trailing x."""
    head, colon, tail = barcode.partition(":")
    if colon and head:
        barcode = tail
    return barcode[:-1] if barcode.endswith("x") else barcode


def suffix_of(barcode):
    """The GEM-group suffix of a barcode (-1, -2, ...), or an empty text."""
    _head, dash, tail = barcode.rpartition("-")
    return dash + tail if dash and tail.isdigit() else ""


def velocity_rows(velocity_barcodes, cells, label):
    """Row numbers of the called barcodes in a delivered velocity matrix, and how they matched:
    exact (as delivered), else normalised (without velocyto's prefix and trailing x), else
    normalised_suffix_1 (the same with -1 appended, when every called barcode ends in -1). A
    step counts only when it finds every called barcode."""
    bare = [bare_velocity_barcode(b) for b in velocity_barcodes]
    suffixes = sorted({suffix_of(c) for c in cells})
    steps = [("exact", "as delivered", velocity_barcodes)]
    steps.append(("normalised", "without a prefix up to the first colon and a trailing x", bare))
    if suffixes == ["-1"]:
        steps.append(("normalised_suffix_1", "the same with -1 appended", [b + "-1" for b in bare]))
    fewest = None
    for step, _form, barcodes in steps:
        index = {b: i for i, b in enumerate(barcodes)}
        missing = [c for c in cells if c not in index]
        if not missing:
            counted = collections.Counter(barcodes)
            repeated = [c for c in cells if counted[c] > 1]
            if repeated:
                fail(
                    f"{label} holds {plural(len(repeated), 'called barcode')} more than once when its barcodes are read "
                    f"without their prefix, as in a file of several samples: {listed(repeated)}"
                )
            return np.fromiter((index[c] for c in cells), dtype=np.int64, count=len(cells)), step
        if fewest is None or len(missing) < len(fewest):
            fewest = missing
    if len(suffixes) > 1 and any(not suffix_of(b) for b in bare):
        fail(
            f"{label} has barcodes without a GEM-group suffix, which are ambiguous because the called barcodes "
            f"carry several ({listed(suffixes)})"
        )
    fail(
        f"{label} does not hold {plural(len(fewest), 'called barcode')}: {listed(fewest)} "
        f"(its barcodes were read {'; '.join(form for _step, form, _barcodes in steps)})"
    )


# ------------------------------------------------------------------------ annotation
def read_name_rules(path, species):
    """Rules of one species: flag -> compiled pattern; an empty dict for other."""
    rules = collections.OrderedDict()
    for line in read_lines(path, "the name rules"):
        if line.startswith("#"):
            continue
        fields = line.split(TAB)
        if fields[0] == "species":
            continue
        if len(fields) != 3:
            fail(f"the name rules file has a line of {len(fields)} fields: {line}")
        if fields[0] == species:
            if fields[1] not in FLAGS:
                fail(f"the name rules file names an unknown flag {fields[1]}")
            rules[fields[1]] = re.compile(fields[2])
    if species != "other":
        missing = [flag for flag in FLAGS if flag not in rules]
        if missing:
            fail(f"the name rules file has no rule for {listed(missing)} of species {species}")
    return rules


def read_gene_table(path):
    rows = [line.split(TAB) for line in read_lines(path, "the gene table")]
    if not rows:
        fail("the gene table is empty; it needs at least its header")
    header = rows[0]
    missing = [c for c in TABLE_COLUMNS if c not in header]
    if missing:
        fail(f"the gene table ({name_of(path)}) lacks the column(s) {listed(missing)}")
    at = {c: header.index(c) for c in TABLE_COLUMNS}
    table = collections.OrderedDict()
    for number_, row in enumerate(rows[1:], start=2):
        if len(row) != len(header):
            fail(f"the gene table ({name_of(path)}) line {number_} has {len(row)} fields under a header of {len(header)}")
        entry = {c: row[at[c]] for c in TABLE_COLUMNS}
        if entry["gene_id"] in table:
            fail(f"the gene table ({name_of(path)}) lists gene {entry['gene_id']} twice")
        if entry["is_exogenous"] not in ("true", "false"):
            fail(f"the gene table ({name_of(path)}) line {number_}: is_exogenous must be true or false")
        table[entry["gene_id"]] = entry
    return table


def annotate(rna, table, exogenous, rules, species):
    """var of the RNA features, in the source's order, and the facts for metrics.json."""
    n = len(rna.keys())
    facts = collections.OrderedDict()
    names = rna.names if rna.names is not None else list(rna.ids)
    if rna.ids is not None:
        feature_id = list(rna.ids)
        gene_id = [unversioned(x) for x in rna.ids]
        counted = collections.Counter(gene_id)
        repeated = [g for g, c in counted.items() if c > 1]
        if repeated:
            shown = [f"{g} ({', '.join(x for x in rna.ids if unversioned(x) == g)})" if any(x != g for x in rna.ids if unversioned(x) == g) else g for g in repeated]
            fail(
                f"{rna.label} lists {plural(len(repeated), 'feature ID')} more than once: {listed(shown)}; "
                "gene IDs (without their version) must be unique"
            )
        facts["var_names"] = "gene_id"
    else:
        feature_id = list(names)
        if table is not None:
            by_symbol = collections.defaultdict(list)
            for key, entry in table.items():
                by_symbol[entry["gene_symbol"]].append(key)
            gene_id, mapped, ambiguous, absent = [], 0, 0, 0
            for symbol in names:
                found = by_symbol.get(symbol, [])
                if len(found) == 1:
                    gene_id.append(found[0])
                    mapped += 1
                else:
                    gene_id.append(symbol)
                    ambiguous += len(found) > 1
                    absent += not found
            facts["var_names"] = "gene_table_by_symbol"
            facts["symbols_mapped_to_gene_id"] = mapped
            facts["symbols_shared_in_gene_table"] = ambiguous
            facts["symbols_not_in_gene_table"] = absent
        else:
            gene_id = list(names)
            facts["var_names"] = "gene_symbol"
        unique = [str(x) for x in anndata.utils.make_index_unique(pd.Index(gene_id))]
        facts["features_renamed"] = sum(a != b for a, b in zip(gene_id, unique))
        if facts["features_renamed"]:
            facts["var_names"] += "_made_unique"
        gene_id = unique
    if rna.ids is not None:
        facts["features_renamed"] = 0

    var = pd.DataFrame(index=pd.Index(gene_id))
    var["feature_id"] = pd.array(feature_id, dtype="string")
    var["gene_id"] = pd.array(gene_id, dtype="string")
    exo = set(exogenous) if exogenous is not None else None
    if table is not None:
        rows = [table.get(g) for g in gene_id]
        facts["features_not_in_gene_table"] = sum(r is None for r in rows)
        symbol = [r["gene_symbol"] if r is not None else names[i] for i, r in enumerate(rows)]
        var["gene_symbol"] = pd.array(symbol, dtype="string")
        var["feature_type"] = pd.array([GEX] * n, dtype="string")
        for column in ("gene_id_versioned", "gene_type", "chromosome", "strand"):
            var[column] = pd.array([r[column] if r is not None and r[column] != "" else None for r in rows], dtype="string")
        for column in ("start", "end"):
            var[column] = pd.array([int(r[column]) if r is not None and r[column] != "" else None for r in rows], dtype="Int64")
        exogenous_flag = [
            (r["is_exogenous"] == "true") if r is not None else (exo is not None and (g in exo or f in exo))
            for r, g, f in zip(rows, gene_id, feature_id)
        ]
    else:
        facts["features_not_in_gene_table"] = None
        symbol = list(names)
        var["gene_symbol"] = pd.array(symbol, dtype="string")
        var["feature_type"] = pd.array([GEX] * n, dtype="string")
        # exogenous features are declared by the user: with nothing declared there are none
        exogenous_flag = [exo is not None and (g in exo or f in exo) for g, f in zip(gene_id, feature_id)]
    for flag in FLAGS:
        if species == "other":
            var[flag] = pd.array([None] * n, dtype="boolean")
        else:
            pattern = rules[flag]
            var[flag] = pd.array([bool(pattern.search(s)) for s in symbol], dtype="boolean")
    var["is_exogenous"] = np.array(exogenous_flag, dtype=bool)
    if exo is not None:
        unknown = sorted(exo - set(gene_id) - set(feature_id))
        facts["exogenous_features_absent_from_matrix"] = len(unknown)
    for flag in FLAGS:
        facts[f"features_{flag}"] = None if species == "other" else int(var[flag].sum())
    facts["features_is_exogenous"] = int(var["is_exogenous"].sum())
    return var, facts


# ------------------------------------------------------------------------ the objects
def checksum_lines(lines):
    digest = hashlib.sha256()
    for line in lines:
        digest.update(line.encode("utf-8"))
        digest.update(NL.encode("utf-8"))
    return digest.hexdigest()


def matrix_checksum(matrix):
    m = sp.csr_matrix(matrix, copy=True)
    m.sum_duplicates()
    m.eliminate_zeros()
    m.sort_indices()
    digest = hashlib.sha256()
    digest.update(np.asarray(m.shape, dtype=np.int64).tobytes())
    for part in (m.indptr, m.indices, m.data):
        digest.update(np.asarray(part, dtype=np.int64).tobytes())
    return digest.hexdigest()


def var_checksum(var):
    lines = [TAB.join(["var_name"] + [str(c) for c in var.columns])]
    for name, row in zip(var.index, var.itertuples(index=False)):
        lines.append(TAB.join([str(name)] + ["NA" if pd.isna(v) else str(v) for v in row]))
    return checksum_lines(lines)


def build_object(matrix, barcodes, var, layers, uns):
    obs = pd.DataFrame(index=pd.Index(barcodes, name="barcode", dtype="string"))
    all_layers = collections.OrderedDict([("raw_counts", matrix)])
    all_layers.update(layers)
    adata = anndata.AnnData(X=matrix, obs=obs, var=var, layers=dict(all_layers), uns={"magic": uns})
    return adata


def layer_names(adata):
    # anndata 0.14 lists X among the layers under the key None
    return sorted(k for k in adata.layers.keys() if k is not None)


def summary_rows(kind, adata):
    rows = [
        (kind, "n_obs", adata.n_obs),
        (kind, "n_vars", adata.n_vars),
        (kind, "layers", ",".join(layer_names(adata))),
        (kind, "X_dtype", str(adata.X.dtype)),
        (kind, "sum:X", int(adata.X.sum())),
    ]
    for layer in layer_names(adata):
        rows.append((kind, f"sum:{layer}", int(adata.layers[layer].sum())))
    rows.append((kind, "barcodes_sha256", checksum_lines(sorted(str(b) for b in adata.obs_names))))
    rows.append((kind, "X_sha256", matrix_checksum(adata.X)))
    rows.append((kind, "var_sha256", var_checksum(adata.var)))
    return rows


def generic_chemistry(value):
    """The generic form of a declared chemistry: 10x_3p for 10x_3p_v3; a value without a 10x
    version stays; None when nothing is declared."""
    if value in ("auto", "unknown"):
        return None
    for end in ("10x_3p", "10x_5p"):
        if value.startswith(end + "_v"):
            return end
    return value


def detected_from_description(description):
    d = description or ""
    if d.startswith("Single Cell 3'"):
        return "10x_3p"
    if d.startswith("Single Cell 5'"):
        return "10x_5p"
    if "Flex" in d or "Fixed RNA" in d:
        return "10x_flex"
    return "unknown"


def one_path(text, label):
    parts = text.split()
    if len(parts) > 1:
        fail(f"{label} must be one file or folder; {len(parts)} were given")
    return parts[0] if parts else ""


def parse_args():
    parser = argparse.ArgumentParser(prog="sc_ingest", add_help=False)
    parser.add_argument("--source", required=True)
    parser.add_argument("--species", required=True)
    parser.add_argument("--chemistry", default=None)
    parser.add_argument("--min-valid-barcodes", default="0.5")
    try:
        args, unknown = parser.parse_known_args(shlex.split(ARGS_TEXT))
    except SystemExit:
        fail("ext.args must give --source and --species (and may give --chemistry and --min-valid-barcodes)")
    if unknown:
        fail(f"ext.args holds an unknown option or value: {' '.join(unknown)}")
    if args.source in LATER_SOURCES:
        fail(f"--source {args.source} is not supported by this module yet")
    if args.source not in SOURCES:
        fail(f"--source must be one of {', '.join(SOURCES)}, not '{args.source}'")
    if args.species not in SPECIES:
        fail(f"--species must be one of {', '.join(SPECIES)}, not '{args.species}'")
    if args.chemistry is not None and args.chemistry not in CHEMISTRIES:
        fail(f"--chemistry must be one of {', '.join(CHEMISTRIES)}, not '{args.chemistry}'")
    try:
        floor = float(args.min_valid_barcodes)
    except ValueError:
        floor = None
    if floor is None or not 0 <= floor <= 1:
        fail(f"--min-valid-barcodes must be a number from 0 to 1, not '{args.min_valid_barcodes}'")
    args.min_valid_barcodes = floor
    return args


def main():
    args = parse_args()
    source = args.source
    matrix_path = one_path(MATRIX, "the matrix input")
    raw_path = one_path(RAW, "the raw matrix input")
    velocity_path = one_path(VELOCITY, "the velocity matrix input")
    metrics_path = one_path(SOURCE_METRICS, "the source metrics input")
    genes_path = one_path(GENES, "the gene table input")
    exogenous_path = one_path(EXOGENOUS, "the exogenous features input")
    rules_path = one_path(NAME_RULES, "the name rules input")
    if not matrix_path:
        fail("no matrix was given")
    if not rules_path:
        fail("the name rules file was not given")

    rules = read_name_rules(rules_path, args.species)
    table = read_gene_table(genes_path) if genes_path else None
    table_ids = set(table) if table is not None else None
    exogenous = [unversioned(x) for x in read_id_list(exogenous_path, "the exogenous features")] if exogenous_path else None
    given = collections.OrderedDict()
    if metrics_path:
        try:
            with open(metrics_path, encoding="utf-8") as handle:
                given = json.load(
                    handle, object_pairs_hook=collections.OrderedDict, parse_float=finite, parse_constant=lambda _name: None
                )
        except (OSError, ValueError) as error:
            fail(f"the source metrics ({name_of(metrics_path)}) are not a JSON file: {error}")
        if not isinstance(given, dict):
            fail(f"the source metrics ({name_of(metrics_path)}) are not a JSON object")
        if given.get("capture_id") not in (None, CAPTURE):
            fail(f"the source metrics belong to capture {given.get('capture_id')}, not {CAPTURE}")
        if given.get("source") not in (None, source):
            fail(f"the source metrics were written by source {given.get('source')}, not {source}")
    declared_given = given.get("chemistry_declared")
    if args.chemistry and declared_given and args.chemistry != declared_given:
        fail(f"--chemistry {args.chemistry} differs from the chemistry {declared_given} that the source metrics declare")
    declared = args.chemistry or declared_given or "unknown"

    warnings = []
    layers = collections.OrderedDict()
    alignment, cell_calling = given.get("alignment", {}), given.get("cell_calling", {})
    description = None
    raw = None
    notes = collections.OrderedDict()

    if source == "starsolo":
        if raw_path:
            fail("the raw matrix of a STARsolo capture is read from its Solo.out folder; no raw matrix input is given")
        called, raw, layers, solo_alignment, solo_cells, solo_warnings = read_starsolo(
            matrix_path, table_ids, args.min_valid_barcodes, declared
        )
        alignment = alignment or solo_alignment
        cell_calling = cell_calling or solo_cells
        warnings.extend(solo_warnings)
    elif source in ("cellranger", "10x_h5"):
        called, attrs = read_10x_h5(matrix_path, "the filtered matrix")
        description = attrs.get("chemistry_description")
        if raw_path:
            raw, _attrs = read_10x_h5(raw_path, "the raw matrix")
        elif source == "cellranger":
            fail("the cellranger source needs the raw matrix (raw_feature_bc_matrix.h5) beside the filtered one")
    elif source == "10x_mtx":
        called = read_mtx_folder(matrix_path, "the filtered matrix", table_ids)
        if raw_path:
            raw = read_mtx_folder(raw_path, "the raw matrix", table_ids)
    elif source == "h5ad":
        called, where, dropped = read_h5ad_counts(matrix_path, "the filtered matrix", table_ids)
        notes["h5ad_counts_from"] = where
        notes["h5ad_obs_columns_left_out"] = dropped
        if raw_path:
            raw, _where, _dropped = read_h5ad_counts(raw_path, "the raw matrix", table_ids)
    else:
        called = read_counts_table(matrix_path, "the filtered matrix", table_ids)
        if raw_path:
            raw = read_counts_table(raw_path, "the raw matrix", table_ids)
    if velocity_path and source in ("cellranger", "starsolo"):
        fail(f"a velocity matrix is read only beside a delivered matrix, not with --source {source}")

    if raw is not None and source != "starsolo":
        if raw.keys() != called.keys() or raw.types != called.types:
            fail("the raw matrix and the filtered matrix hold different features (or the same in another order)")
        rows_of(raw, called.barcodes, "the raw matrix")

    # RNA features stay in the object; every other feature type is counted and left out.
    # The protein object (Antibody Capture without the hashtags of the pool) is written here
    # from the same split when it is added.
    by_type = collections.Counter(called.types)
    rna_columns = np.array([i for i, t in enumerate(called.types) if t == GEX], dtype=np.int64)
    if rna_columns.size == 0:
        fail(f"the filtered matrix holds no {GEX} features (feature types: {listed(sorted(by_type))})")
    pick = lambda values: [values[i] for i in rna_columns] if values is not None else None  # noqa: E731
    rna = Counts(called.matrix[:, rna_columns], called.barcodes, pick(called.ids), pick(called.names), [GEX] * rna_columns.size, called.label)
    var, facts = annotate(rna, table, exogenous, rules, args.species)
    if args.species == "other":
        warnings.append("name_rules_species_other")
        print(
            "WARNING: --species other: no gene-name rules, so is_mito, is_ribo, is_hb and is_malat1 are null",
            file=sys.stderr,
        )
    if facts.get("features_not_in_gene_table"):
        warnings.append(f"features_not_in_gene_table:{facts['features_not_in_gene_table']}")
    if facts.get("features_renamed"):
        warnings.append(f"features_renamed:{facts['features_renamed']}")

    # a delivered velocity matrix: its layers on the called barcodes (by ID, see velocity_rows)
    # and on the RNA features (by gene ID without version, or by symbol for a symbol-only matrix)
    if velocity_path:
        if os.path.isdir(velocity_path):
            velocity = read_velocyto_folder(velocity_path, "the velocity matrix")
        elif h5py.is_hdf5(velocity_path):
            velocity = read_loom(velocity_path, "the velocity matrix")
        else:
            fail(f"the velocity matrix ({name_of(velocity_path)}) is neither a folder of spliced and unspliced matrices nor a loom file")
        object_keys = [unversioned(x) for x in rna.ids] if rna.ids is not None else list(rna.names)
        for layer, counts in velocity.items():
            source_keys = [unversioned(x) for x in counts.ids] if rna.ids is not None else list(counts.names)
            where = {k: i for i, k in enumerate(source_keys)}
            missing = [k for k in object_keys if k not in where]
            if missing:
                fail(f"the velocity matrix ({layer}) lacks {plural(len(missing), 'feature')} of the counts: {listed(missing)}")
            columns = np.fromiter((where[k] for k in object_keys), dtype=np.int64, count=len(object_keys))
            rows, notes["velocity_barcodes_matched"] = velocity_rows(counts.barcodes, rna.barcodes, f"the velocity matrix ({layer})")
            layers[layer] = counts.matrix[rows][:, columns]

    detected = given.get("chemistry_detected")
    description = given.get("chemistry_description", description)
    if detected is None and description:
        detected = detected_from_description(description)
    if detected is None and source == "starsolo":
        # STARsolo detects nothing: it counts with the whitelist and UMI length of the declared
        # chemistry, so the declared chemistry is the one the counts were made with
        detected = generic_chemistry(declared)

    uns = collections.OrderedDict(
        capture_id=CAPTURE,
        source=source,
        species=args.species,
        chemistry_declared=declared,
        chemistry_detected=detected,
        counts_layer_for_de="raw_counts",
        var_names=facts["var_names"],
        gene_table=table is not None,
    )
    filtered = build_object(rna.matrix, rna.barcodes, var, layers, dict(uns, object="filtered"))
    filtered.write_h5ad(f"{PREFIX}.filtered.h5ad", compression="gzip")
    summary = summary_rows("filtered", filtered)

    unfiltered = None
    if raw is not None:
        raw_rna = raw.matrix[:, rna_columns]
        totals = np.asarray(raw_rna.sum(axis=1)).ravel()
        called_set = set(rna.barcodes)
        keep = np.array([t > 0 or b in called_set for t, b in zip(totals, raw.barcodes)], dtype=bool)
        kept = np.flatnonzero(keep)
        unfiltered = build_object(raw_rna[kept], [raw.barcodes[i] for i in kept], var, {}, dict(uns, object="unfiltered"))
        unfiltered.write_h5ad(f"{PREFIX}.unfiltered.h5ad", compression="gzip")
        summary.extend(summary_rows("unfiltered", unfiltered))

    with open(f"{PREFIX}.ingest_summary.tsv", "w", encoding="utf-8") as out:
        out.write(TAB.join(("object", "key", "value")) + NL)
        for row in summary:
            out.write(TAB.join(str(v) for v in row) + NL)

    per_cell = np.asarray(rna.matrix.sum(axis=1)).ravel()
    genes_per_cell = np.diff(rna.matrix.indptr)
    if rna.matrix.shape[0] == 0:
        warnings.append("no_called_cells")
    metrics = collections.OrderedDict()
    metrics["capture_id"] = CAPTURE
    metrics["source"] = source
    metrics["species"] = args.species
    metrics["chemistry_declared"] = declared
    metrics["chemistry_forced"] = given.get("chemistry_forced")
    metrics["chemistry_detected"] = detected
    metrics["chemistry_description"] = description
    for key, value in given.items():
        if key not in metrics and key not in ("alignment", "cell_calling"):
            metrics[key] = value
    if source == "starsolo":
        metrics["min_valid_barcodes"] = args.min_valid_barcodes
    metrics.setdefault("min_valid_barcodes", None)
    metrics["alignment"] = alignment
    metrics["cell_calling"] = cell_calling
    metrics["barcodes"] = unfiltered.n_obs if unfiltered is not None else None
    metrics["barcodes_in_source"] = len(raw.barcodes) if raw is not None else None
    metrics["barcodes_without_counts_left_out"] = (len(raw.barcodes) - unfiltered.n_obs) if raw is not None else None
    metrics["cells"] = int(rna.matrix.shape[0])
    metrics["total_counts"] = int(per_cell.sum())
    metrics["median_counts_per_cell"] = float(np.median(per_cell)) if per_cell.size else None
    metrics["median_genes_per_cell"] = float(np.median(genes_per_cell)) if genes_per_cell.size else None
    metrics["features_by_type"] = collections.OrderedDict(sorted(by_type.items()))
    metrics["features_rna"] = int(rna_columns.size)
    metrics["features_left_out"] = int(len(called.types) - rna_columns.size)
    metrics.update(facts)
    metrics["layers"] = layer_names(filtered)
    metrics["gene_table"] = table is not None
    metrics.update(notes)
    metrics["warnings"] = warnings
    with open(f"{PREFIX}.metrics.json", "w", encoding="utf-8") as out:
        json.dump(metrics, out, indent=2, allow_nan=False)
        out.write(NL)

    for warning in warnings:
        print(f"warning: {warning}")
    print(
        f"{CAPTURE}: {source}; {metrics['cells']} cells x {metrics['features_rna']} RNA features; "
        f"unfiltered barcodes {metrics['barcodes']}; layers {', '.join(metrics['layers'])}"
    )

    with open("versions.yml", "w", encoding="utf-8") as out:
        out.write(f'"{PROCESS}":' + NL)
        for tool, version in (
            ("python", platform.python_version()),
            ("anndata", importlib.metadata.version("anndata")),
            ("h5py", h5py.__version__),
            ("numpy", np.__version__),
            ("pandas", pd.__version__),
            ("scipy", scipy.__version__),
        ):
            out.write(f"    {tool}: {version}" + NL)


if __name__ == "__main__":
    try:
        main()
    except InputError as error:
        print(f"ERROR: Capture {CAPTURE}: {error}", file=sys.stderr)
        sys.exit(error.status)
