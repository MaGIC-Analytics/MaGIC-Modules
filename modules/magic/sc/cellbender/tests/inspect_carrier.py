#!/usr/bin/env python3
"""Facts about a denoised-counts carrier, as JSON on standard output, for the tests of
SC_CELLBENDER, SC_SOUPX and SC_DECONTX.

Usage (in an image with anndata):
  inspect_carrier.py CARRIER FILTERED [UNFILTERED]

FILTERED and UNFILTERED are the objects SC_INGEST wrote, with its <id>.ingest_summary.tsv beside
FILTERED: `inputs_unchanged` compares each object's counts with the checksum in that file.
"""
import glob
import hashlib
import json
import os
import sys

import anndata
import h5py
import numpy as np
import scipy.sparse as sp


def matrix_checksum(matrix):
    """The X_sha256 of SC_INGEST: shape, then the canonical CSR arrays, all as int64."""
    m = sp.csr_matrix(matrix, copy=True)
    m.sum_duplicates()
    m.eliminate_zeros()
    m.sort_indices()
    digest = hashlib.sha256()
    digest.update(np.asarray(m.shape, dtype=np.int64).tobytes())
    for part in (m.indptr, m.indices, m.data):
        digest.update(np.asarray(part, dtype=np.int64).tobytes())
    return digest.hexdigest()


def main(carrier_path, filtered_path, unfiltered_path=None):
    carrier = anndata.read_h5ad(carrier_path)
    filtered = anndata.read_h5ad(filtered_path)
    inputs = {"filtered": filtered}
    if unfiltered_path:
        inputs["unfiltered"] = anndata.read_h5ad(unfiltered_path)
    source = inputs.get("unfiltered", filtered)
    raw = sp.csr_matrix(source.layers["raw_counts"])[source.obs_names.get_indexer(carrier.obs_names)].astype(np.float64)

    summary_file = glob.glob(os.path.join(os.path.dirname(filtered_path), "*.ingest_summary.tsv"))[0]
    with open(summary_file, encoding="utf-8") as handle:
        recorded = {tuple(line.split("\t")[:2]): line.rstrip("\n").split("\t")[2] for line in handle}
    unchanged = {
        name: all(matrix_checksum(m) == recorded[(name, "X_sha256")] for m in (o.X, o.layers["raw_counts"]))
        for name, o in inputs.items()
    }

    with h5py.File(carrier_path, "r") as h5:
        compression = str(h5["X"]["data"].compression)
        other = sorted(
            f"{group}/{key}"
            for group in ("layers", "obsm", "obsp", "varm", "varp", "uns")
            for key in (h5[group] if group in h5 else ())
        )
    other += [f"obs/{c}" for c in carrier.obs.columns] + [f"var/{c}" for c in carrier.var.columns]
    if carrier.raw is not None:
        other.append("raw")

    denoised = sp.csr_matrix(carrier.X).astype(np.float64)
    before = np.asarray(raw.sum(axis=1)).ravel()
    after = np.asarray(denoised.sum(axis=1)).ravel()
    removed = (before - after)[before > 0] / before[before > 0]
    excess = (denoised - raw).data
    above = excess[excess > 0]
    json.dump(
        {
            "n_obs": carrier.n_obs,
            "n_vars": carrier.n_vars,
            "same_barcodes": list(carrier.obs_names) == list(filtered.obs_names),
            "same_genes": list(carrier.var_names) == list(filtered.var_names),
            "other_content": other,
            "format": carrier.X.format if sp.issparse(carrier.X) else "dense",
            "dtype": str(carrier.X.dtype),
            "compression": compression,
            "sum": float(denoised.sum()),
            "raw_sum": float(raw.sum()),
            "is_integer": bool(np.all(denoised.data == np.round(denoised.data))),
            "lowest_value": float(denoised.data.min()) if denoised.nnz else 0.0,
            "entries_above_raw": int(above.size),
            "largest_excess": float(above.max()) if above.size else 0.0,
            "fraction_removed": float(1 - after.sum() / before.sum()) if before.sum() else None,
            "cell_removed": [float(removed.min()), float(removed.max())] if removed.size else None,
            "cells_emptied": int(((before > 0) & (after == 0)).sum()),
            "matrix_sha256": hashlib.sha256(
                b"".join(np.asarray(p).tobytes() for p in (denoised.indptr, denoised.indices, denoised.data))
            ).hexdigest(),
            "inputs_unchanged": unchanged,
        },
        sys.stdout,
    )


if __name__ == "__main__":
    main(*sys.argv[1:4])
