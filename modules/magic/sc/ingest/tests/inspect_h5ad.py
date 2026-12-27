#!/usr/bin/env python3
"""Facts about an object written by SC_INGEST, as JSON on standard output, for the tests.

Usage (in the module's container):
  inspect_h5ad.py describe H5AD
      shape, obs and var, each layer's dtype, format and sum, uns["magic"], the X total per
      barcode, whether X equals layers["raw_counts"], and the compression of X and the layers
  inspect_h5ad.py compare H5AD LAYER FOLDER MATRIX_FILE [SUFFIX]
      whether LAYER (or X) equals the matrix MATRIX_FILE of FOLDER (features x barcodes, with
      barcodes.tsv and features.tsv or genes.tsv beside it) on the object's barcodes and
      features, both matched by ID (features by var["feature_id"]; SUFFIX is appended to the
      object's barcodes first)
"""
import gzip
import json
import os
import sys

import anndata
import h5py
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp


def plain(value):
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, np.ndarray):
        return [plain(v) for v in value.tolist()]
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if value is pd.NA or (isinstance(value, float) and np.isnan(value)):
        return None
    return value


def matrix_facts(m):
    return {
        "dtype": str(m.dtype),
        "format": m.format if sp.issparse(m) else "dense",
        "sum": int(m.sum()),
    }


def describe(path):
    adata = anndata.read_h5ad(path)
    with h5py.File(path, "r") as h5:
        compression = sorted({str(g["data"].compression) for g in [h5["X"]] + list(h5["layers"].values())})
    layers = {k: matrix_facts(v) for k, v in adata.layers.items() if k is not None}
    totals = np.asarray(adata.X.sum(axis=1)).ravel()
    same = "raw_counts" in adata.layers and (adata.X != adata.layers["raw_counts"]).nnz == 0
    var = {c: [plain(v) for v in adata.var[c].astype(object)] for c in adata.var.columns}
    return {
        "n_obs": adata.n_obs,
        "n_vars": adata.n_vars,
        "obs_index_name": adata.obs.index.name,
        "obs_columns": [str(c) for c in adata.obs.columns],
        "obs_names": [str(b) for b in adata.obs_names],
        "var_names": [str(g) for g in adata.var_names],
        "var": var,
        "var_dtypes": {c: str(t) for c, t in adata.var.dtypes.items()},
        "X": matrix_facts(adata.X),
        "layers": layers,
        "compression": compression,
        "x_equals_raw_counts": bool(same),
        "uns_magic": plain(dict(adata.uns.get("magic", {}))),
        "totals": {str(b): int(t) for b, t in zip(adata.obs_names, totals)},
    }


def lines(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle if line.strip()]


def first_existing(folder, names):
    for name in names:
        for candidate in (name, name + ".gz"):
            if os.path.exists(os.path.join(folder, candidate)):
                return os.path.join(folder, candidate)
    raise SystemExit(f"no {names} in {folder}")


def compare(path, layer, folder, matrix_file, suffix=""):
    adata = anndata.read_h5ad(path)
    mine = adata.X if layer == "X" else adata.layers[layer]
    barcodes = [line.split("\t")[0] for line in lines(first_existing(folder, ["barcodes.tsv"]))]
    features = [line.split("\t")[0] for line in lines(first_existing(folder, ["features.tsv", "genes.tsv"]))]
    with (gzip.open if matrix_file.endswith(".gz") else open)(os.path.join(folder, matrix_file), "rb") as handle:
        theirs = sp.csr_matrix(sp.coo_matrix(scipy.io.mmread(handle)).T)
    rows = [barcodes.index(b + suffix) for b in adata.obs_names]
    cols = [features.index(f) for f in adata.var["feature_id"]]
    expected = theirs[rows][:, cols]
    differ = int((sp.csr_matrix(mine).astype(np.int64) != expected.astype(np.int64)).nnz)
    return {"equal": differ == 0, "entries_differing": differ, "sum": int(expected.sum())}


if __name__ == "__main__":
    command = sys.argv[1]
    result = describe(sys.argv[2]) if command == "describe" else compare(*sys.argv[2:7])
    json.dump(result, sys.stdout)
