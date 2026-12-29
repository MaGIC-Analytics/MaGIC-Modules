#!/usr/bin/env python3
"""A carrier of denoised counts and its ambient summary, for the tests.

Usage: make_carrier.py FILTERED_H5AD FOLDER CAPTURE [--form h5ad|h5] [--values whole|fractions]
                       [--empty N] [--spoil no_cell|no_gene|negative|other_flag|other_capture]

The counts are the raw counts thinned to about 90% (seeded), as whole numbers or as fractions; the
first N cells of the capture get none. Cells and genes are written in another order than in the
capture. The form h5 is that of CellBender's own output, with 5 barcodes more than the called cells.
"""
import argparse
import json

import anndata
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

parser = argparse.ArgumentParser()
parser.add_argument("filtered")
parser.add_argument("folder")
parser.add_argument("capture")
parser.add_argument("--form", default="h5ad")
parser.add_argument("--values", default="whole")
parser.add_argument("--empty", type=int, default=0)
parser.add_argument("--spoil")
args = parser.parse_args()

rng = np.random.default_rng(42)
adata = anndata.read_h5ad(args.filtered)
raw = adata.layers["raw_counts"].toarray()
counts = rng.binomial(raw, 0.9) if args.values == "whole" else raw * 0.9
counts[:args.empty] = 0
barcodes, genes = np.array(adata.obs_names, dtype=object), np.array(adata.var_names, dtype=object)
if args.form == "h5":
    counts = np.vstack([counts, np.ones((5, counts.shape[1]), dtype=counts.dtype)])
    barcodes = np.concatenate([barcodes, [f"BACKGROUND{i}" for i in range(5)]])
rows, columns = rng.permutation(len(barcodes)), rng.permutation(len(genes))
if args.spoil == "no_cell":
    rows = rows[rows != 7]
if args.spoil == "no_gene":
    columns = columns[columns != 7]
if args.spoil == "negative":
    counts[3, 5] = -1
matrix, barcodes, genes = sp.csr_matrix(counts[rows][:, columns]), barcodes[rows], genes[columns]

path = f"{args.folder}/{args.capture}.denoised.{args.form}"
if args.form == "h5ad":
    anndata.AnnData(X=matrix, obs=pd.DataFrame(index=barcodes), var=pd.DataFrame(index=genes)).write_h5ad(path)
else:
    by_cell = matrix.tocsr()
    with h5py.File(path, "w") as h5:
        group = h5.create_group("matrix")
        group["data"], group["indices"], group["indptr"] = by_cell.data, by_cell.indices, by_cell.indptr
        group["shape"] = np.array([len(genes), len(barcodes)])
        group["barcodes"] = np.array([b.encode() for b in barcodes])
        group["features/id"] = np.array([g.encode() for g in genes])

whole = args.values == "whole"
summary = {
    "capture_id": "PRJ042_S99" if args.spoil == "other_capture" else args.capture,
    "method": "cellbender",
    "skipped": False,
    "skip_reason": None,
    "is_integer": not whole if args.spoil == "other_flag" else whole,
    "cells": adata.n_obs,
    "counts_before": int(raw.sum()),
    "counts_after": round(float(counts.sum()), 3),
    "fraction_removed": 0.1,
    "fraction_removed_per_cell": None,
    "warnings": ["called_cells_emptied"] if args.empty else [],
}
with open(f"{args.folder}/{args.capture}.ambient_summary.json", "w", encoding="utf-8") as handle:
    json.dump(summary, handle)
