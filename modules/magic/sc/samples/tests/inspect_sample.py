#!/usr/bin/env python3
"""Facts about a sample object, as JSON on standard output, for the tests.

Usage: inspect_sample.py SAMPLE_H5AD FILTERED_H5AD [CARRIER_H5AD]

The object itself (obs with its types, layers, compression, uns["magic"]), and whether its counts,
its layers and its var are those of the filtered object of the capture; with a carrier, whether
denoised_counts is the carrier on the cells and genes of the object, both matched by ID.
"""
import json
import sys

import anndata
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp


def plain(value):
    if value is None or value is pd.NA or (isinstance(value, float) and np.isnan(value)):
        return None
    return value.item() if isinstance(value, np.generic) else value


def same(a, b):
    return a.shape == b.shape and (sp.csr_matrix(a) != sp.csr_matrix(b)).nnz == 0


sample, filtered = anndata.read_h5ad(sys.argv[1]), anndata.read_h5ad(sys.argv[2])
layers = sorted(k for k in sample.layers if k is not None)
uns = {k: plain(v) for k, v in sample.uns["magic"].items()}
captures = json.loads(uns.pop("captures"))
source = {k: plain(v) for k, v in filtered.uns["magic"].items()}
with h5py.File(sys.argv[1], "r") as h5:
    compression = sorted({str(g["data"].compression) for g in [h5["X"], *h5["layers"].values()]})
facts = {
    "n_obs": sample.n_obs,
    "index_name": sample.obs.index.name,
    "cell_ids": [str(c) for c in sample.obs_names],
    "obs": {c: [plain(v) for v in sample.obs[c].astype(object)] for c in sample.obs},
    "obs_dtypes": {c: str(t) for c, t in sample.obs.dtypes.items()},
    "categories": {c: [str(v) for v in sample.obs[c].cat.categories] for c in sample.obs if sample.obs[c].dtype == "category"},
    "layers": layers,
    "layer_dtypes": {k: str(sample.layers[k].dtype) for k in layers},
    "compression": compression,
    "uns": uns,
    "captures": captures,
    "uns_of_capture_kept": all(uns[k] == v for k, v in source.items() if k not in ("object", "counts_layer_for_de")),
    "x_is_raw_counts": same(sample.X, sample.layers["raw_counts"]),
    "as_in_capture": sorted(k for k in filtered.layers if k is not None and same(sample.layers[k], filtered.layers[k])),
    "var_as_in_capture": sample.var.equals(filtered.var),
    "barcodes_as_in_capture": list(sample.obs["barcode"]) == list(filtered.obs_names),
    "empty_rows": int((np.asarray(sample.layers["denoised_counts"].sum(axis=1)).ravel() == 0).sum()) if "denoised_counts" in layers else None,
    "denoised_as_in_carrier": None,
}
if len(sys.argv) > 3:
    carrier = anndata.read_h5ad(sys.argv[3])[list(sample.obs["barcode"]), list(sample.var_names)]
    facts["denoised_as_in_carrier"] = bool(np.allclose(carrier.X.toarray(), sample.layers["denoised_counts"].toarray(), rtol=1e-6, atol=0))
json.dump(facts, sys.stdout)
