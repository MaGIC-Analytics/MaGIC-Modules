#!/usr/bin/env python3
# SC_SAMPLES (magic): the called cells of a capture become the object of a biological sample,
# <sample>.sample.h5ad. The counts of the capture stay as they are; the denoised counts of the
# ambient step and the doublet calls of the capture are attached to them, and the summaries of both
# steps travel in uns["magic"]["captures"], so that a step that reads the sample object needs no
# other file. No cell is removed here.
#
# Built for a capture that is one sample. The object of a sample is put together from parts, one per
# capture (Capture below): splitting a pooled capture by its assignment table gives several samples
# parts of one capture, and a sample from several captures has several parts. Neither is supported
# yet, and the task says so.
#
# Every file that is given must fit the called cells exactly: a missing cell fails the task and is
# never filled in.
#
# Template rule: this file holds no dollar sign and no backslash (chr() gives newline and tab).

import os
import sys

for _variable, _folder in (("NUMBA_CACHE_DIR", ".numba"), ("MPLCONFIGDIR", ".mpl"), ("CUPY_CACHE_DIR", ".cupy")):
    os.environ[_variable] = os.path.join(os.getcwd(), _folder)
    os.makedirs(os.environ[_variable], exist_ok=True)

import csv
import importlib.metadata
import json
import math
import platform
import shlex

import anndata
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

TASK = "${meta.id}"
PROCESS = "${task.process}"
ARGS_TEXT = r"""${task.ext.args ?: ''}"""
DEFINITION = r"""${groovy.json.JsonOutput.toJson(samples)}"""
FILES = {
    "filtered": "${filtered}",
    "denoised": "${denoised}",
    "ambient_summary": "${ambient_summary}",
    "doublets": "${doublets}",
    "doublet_summary": "${doublet_summary}",
    "assignments": "${assignments}",
    "splice": "${splice}",
}

NL, TAB = chr(10), chr(9)
COUNTS, DENOISED = "raw_counts", "denoised_counts"
SPLICE_LAYERS = ("spliced", "unspliced")
CALLS = ("doublet", "singlet")
THIRD_CALLERS = ("scrublet", "solo")
TOOLS = ("scdblfinder", "doubletdetection", "solo_or_scrublet")
DOUBLET_COLUMNS = (
    ["barcode"] + [f"{tool}_{part}" for tool in TOOLS for part in ("score", "call")]
    + ["third_caller", "doublet_votes", "doublet_consensus"]
)
INT32_MAX = 2147483647


class InputError(Exception):
    pass


def fail(text):
    raise InputError(text)


def one_file(name):
    """The path of an input that is one file, or None when it is not given."""
    paths = FILES[name].split()
    if len(paths) > 1:
        fail(f"{len(paths)} files are given as {name}; a sample from several captures is not supported yet")
    return paths[0] if paths else None


def listed(items, limit=3):
    return ", ".join(str(item) for item in list(items)[:limit])


# --------------------------------------------------------------------------- the definition
def read_definition():
    """The one row of the sample definition: the sample, its capture and its pool."""
    rows = json.loads(DEFINITION)
    if not isinstance(rows, list) or not rows or not all(isinstance(row, dict) for row in rows):
        fail("the sample definition is a list of maps with the keys sample, capture_id and pool_id")
    for row in rows:
        if not row.get("sample") or not row.get("capture_id"):
            fail("a row of the sample definition lacks sample or capture_id")
    if one_file("assignments"):
        fail("an assignment table is given; splitting a pooled capture into its samples is not supported yet")
    if len({row["sample"] for row in rows}) > 1:
        fail(f"the capture gives several samples ({listed(row['sample'] for row in rows)}); this is not supported yet")
    if len(rows) > 1:
        fail(f"the sample {rows[0]['sample']} comes from several captures; this is not supported yet")
    if rows[0].get("pool_id"):
        fail(f"the capture is the pool {rows[0]['pool_id']}, whose cells need an assignment table; this is not supported yet")
    if one_file("splice"):
        fail("a splice archive is given; attaching one is not supported yet")
    return rows[0]


# ------------------------------------------------------------------------------- one capture
def read_json(name, capture_id):
    path = one_file(name)
    if path is None:
        return None
    with open(path, encoding="utf-8") as handle:
        summary = json.load(handle)
    if summary["capture_id"] != capture_id:
        fail(f"the {name.replace('_', ' ')} ({path}) belongs to the capture {summary['capture_id']}, not {capture_id}")
    return summary


def read_filtered(capture_id):
    path = one_file("filtered")
    if path is None:
        fail("the filtered object of the capture is not given")
    try:
        adata = anndata.read_h5ad(path)
    except Exception as error:
        raise InputError(f"the filtered object ({path}) cannot be read as .h5ad: {error}") from error
    if COUNTS not in adata.layers:
        fail(f"the filtered object ({path}) has no layer '{COUNTS}'")
    if "magic" not in adata.uns:
        fail(f"the filtered object ({path}) has no uns['magic']; an object of sc/ingest is expected")
    found = adata.uns["magic"].get("capture_id")
    if found != capture_id:
        fail(f"the filtered object ({path}) belongs to the capture {found}, not {capture_id}")
    return adata


def read_carrier(path):
    """The denoised counts with their barcodes and gene IDs: an .h5ad with the counts in X, or
    CellBender's own .h5 in the layout of Cell Ranger."""
    try:
        if path.endswith(".h5ad"):
            carrier = anndata.read_h5ad(path)
            return sp.csr_matrix(carrier.X), carrier.obs_names, carrier.var_names
        with h5py.File(path, "r") as h5:
            group = h5["matrix"]
            shape = tuple(int(n) for n in group["shape"][()])
            matrix = sp.csc_matrix((group["data"][()], group["indices"][()], group["indptr"][()]), shape=shape).T.tocsr()
            barcodes = pd.Index([b.decode() for b in group["barcodes"][()]])
            genes = pd.Index([g.decode() for g in group["features/id"][()]])
        return matrix, barcodes, genes
    except Exception as error:
        raise InputError(f"the denoised counts ({path}) cannot be read: {error}") from error


def attach_denoised(adata, summary):
    """The layer of the denoised counts in the order of the called cells, and whether it holds
    whole numbers. None when the ambient step gave no counts."""
    path = one_file("denoised")
    if path is None:
        if summary is not None and not summary["skipped"]:
            fail("the ambient summary says that counts were denoised, but no denoised counts are given")
        return None
    if summary is None:
        fail("denoised counts are given without the ambient summary of the capture")
    matrix, barcodes, genes = read_carrier(path)
    for what, index in (("barcode", barcodes), ("gene", genes)):
        if index.has_duplicates:
            fail(f"the denoised counts ({path}) list the {what} {index[index.duplicated()][0]} twice")
    rows, columns = barcodes.get_indexer(adata.obs_names), genes.get_indexer(adata.var_names)
    if (rows < 0).any():
        fail(f"{(rows < 0).sum()} called cells are missing from the denoised counts ({path}), for example {listed(adata.obs_names[rows < 0])}")
    # CellBender's own file may hold every barcode it was given
    if path.endswith(".h5ad") and len(barcodes) != adata.n_obs:
        fail(f"the denoised counts ({path}) hold {len(barcodes)} cells, the capture has {adata.n_obs} called cells")
    if (columns < 0).any() or len(genes) != adata.n_vars:
        fail(f"the denoised counts ({path}) do not have the {adata.n_vars} genes of the capture")
    matrix = sp.csr_matrix(matrix[rows][:, columns])
    matrix.eliminate_zeros()
    matrix.sort_indices()
    if not np.isfinite(matrix.data).all() or (matrix.data < 0).any() or (matrix.data > INT32_MAX).any():
        fail(f"the denoised counts ({path}) hold a value that is not a count (negative, not finite or above {INT32_MAX})")
    whole = bool(np.all(matrix.data == np.round(matrix.data)))
    if summary["is_integer"] is not whole:
        fail(
            f"the ambient summary says is_integer {json.dumps(summary['is_integer'])}, but the denoised counts ({path}) "
            + ("are whole numbers" if whole else "hold fractions")
        )
    adata.layers[DENOISED] = matrix.astype(np.int32 if whole else np.float32)
    return whole


def read_doublets(barcodes, summary):
    """The doublet columns of obs in the order of the called cells."""
    path = one_file("doublets")
    if (path is None) != (summary is None):
        fail("the doublet table and the doublet summary of a capture are given together or not at all")
    if path is None:
        rows = {}
    else:
        with open(path, encoding="utf-8", newline="") as handle:
            reader = csv.reader(handle, delimiter=TAB, quoting=csv.QUOTE_NONE)
            if next(reader, []) != DOUBLET_COLUMNS:
                fail(f"the doublet table ({path}) does not have the columns {', '.join(DOUBLET_COLUMNS)}")
            rows = {}
            for fields in reader:
                if len(fields) != len(DOUBLET_COLUMNS):
                    fail(f"the doublet table ({path}) has a row with {len(fields)} fields; {len(DOUBLET_COLUMNS)} are expected")
                if fields[0] in rows:
                    fail(f"the doublet table ({path}) lists the barcode {fields[0]} twice")
                rows[fields[0]] = dict(zip(DOUBLET_COLUMNS, fields))
        lacking = [b for b in barcodes if b not in rows]
        if lacking:
            fail(f"{len(lacking)} called cells are missing from the doublet table ({path}), for example {listed(lacking)}")
        if len(rows) != len(barcodes):
            others = rows.keys() - set(barcodes)
            fail(f"the doublet table ({path}) has {len(others)} barcodes that are not called cells, for example {listed(sorted(others))}")

    def column(name, convert):
        values = []
        # without a table no caller gave an answer
        for row in ([rows[b] for b in barcodes] if path else []):
            try:
                values.append(convert(row[name]))
            except (KeyError, ValueError):
                fail(f"the doublet table ({path}) has '{row[name]}' in {name} of the cell {row['barcode']}")
        return values

    def score(text):
        value = float(text) if text else math.nan
        if text and not math.isfinite(value):
            raise ValueError
        return value

    def one_of(*allowed):
        known = {name: name for name in allowed} | {"": None}
        return lambda text: known[text]

    def votes(text):
        return {str(n): n for n in range(len(TOOLS) + 1)}[text]

    n = len(barcodes)
    obs = {}
    for tool in TOOLS:
        obs[f"{tool}_score"] = np.array(column(f"{tool}_score", score) or [math.nan] * n, dtype=np.float64)
        obs[f"{tool}_call"] = pd.Categorical(column(f"{tool}_call", one_of(*CALLS)) or [None] * n, categories=CALLS)
    obs["third_caller"] = pd.Categorical(column("third_caller", one_of(*THIRD_CALLERS)) or [None] * n, categories=THIRD_CALLERS)
    obs["doublet_votes"] = np.array(column("doublet_votes", votes) or [0] * n, dtype=np.int32)
    obs["doublet_consensus"] = np.array(
        column("doublet_consensus", lambda text: {"true": True, "false": False}[text]) or [False] * n, dtype=bool
    )
    if path:
        called = sum((obs[f"{tool}_call"] == "doublet").astype(int) for tool in TOOLS)
        if (called != obs["doublet_votes"]).any():
            fail(f"the votes of the doublet table ({path}) are not the numbers of its doublet calls")
        doublets = summary["consensus"]["doublets"] if summary["consensus"] else 0
        if summary["cells"] != n or doublets != obs["doublet_consensus"].sum():
            fail(f"the doublet table ({path}) and the doublet summary do not have the same cells and consensus doublets")
    return obs


class Capture:
    """The called cells of one capture with everything that belongs to them."""

    def __init__(self, row):
        self.id = row["capture_id"]
        self.pool_id = row.get("pool_id") or None
        self.adata = read_filtered(self.id)
        ambient, doublets = read_json("ambient_summary", self.id), read_json("doublet_summary", self.id)
        self.denoised_integer = attach_denoised(self.adata, ambient)
        self.doublets = read_doublets(list(self.adata.obs_names), doublets)
        self.record = {
            "capture_id": self.id,
            "pool_id": self.pool_id,
            "called_cells": self.adata.n_obs,
            "ambient": ambient,
            "doublets": doublets,
        }


# ------------------------------------------------------------------------------- the sample
def sample_object(sample, capture):
    """The sample object of a capture that is one sample."""
    adata = capture.adata
    barcodes, n = list(adata.obs_names), adata.n_obs
    obs = {
        "barcode": pd.array(barcodes, dtype="string"),
        "sample": pd.Categorical([sample] * n, categories=[sample]),
        "capture_id": pd.Categorical([capture.id] * n, categories=[capture.id]),
        "pool_id": pd.Categorical([capture.pool_id] * n, categories=[capture.pool_id] if capture.pool_id else ["none"]),
    }
    if not capture.pool_id:
        obs["pool_id"] = obs["pool_id"].remove_unused_categories()
    index = pd.Index([f"{sample}__{barcode}" for barcode in barcodes], name="cell_id", dtype="string")
    adata.obs = pd.DataFrame({**obs, **capture.doublets}, index=index)
    attached = DENOISED in adata.layers
    record = capture.record
    adata.uns["magic"] = {
        **adata.uns["magic"],
        "object": "sample",
        "sample": sample,
        "counts_layer_for_de": DENOISED if attached and capture.denoised_integer else COUNTS,
        "denoised_counts_from": record["ambient"]["method"] if attached else None,
        "splice_layers_from": adata.uns["magic"].get("source") if all(k in adata.layers for k in SPLICE_LAYERS) else None,
        "doublet_calls_attached": record["doublets"] is not None,
        # the summaries of the ambient and the doublet step of every capture of the sample
        "captures": json.dumps([record]),
    }
    return adata


def main():
    if shlex.split(ARGS_TEXT):
        fail(f"the module has no options; ext.args holds {ARGS_TEXT.strip()}")
    row = read_definition()
    adata = sample_object(row["sample"], Capture(row))
    adata.write_h5ad(f"{row['sample']}.sample.h5ad", compression="gzip")
    layers = ", ".join(sorted(name for name in adata.layers if name is not None))
    print(f"SC_SAMPLES: {row['sample']}: {adata.n_obs} cells from the capture {row['capture_id']}; layers {layers}")

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write(f'"{PROCESS}":{NL}    python: {platform.python_version()}{NL}')
        for tool in ("anndata", "h5py", "numpy", "pandas", "scipy"):
            handle.write(f"    {tool}: {importlib.metadata.version(tool)}{NL}")


if __name__ == "__main__":
    try:
        main()
    except InputError as problem:
        sys.exit(f"SC_SAMPLES: {TASK}: {problem}")
