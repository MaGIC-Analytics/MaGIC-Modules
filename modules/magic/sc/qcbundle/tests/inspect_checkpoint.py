#!/usr/bin/env python3
"""Facts about the checkpoint of a bundle, as JSON on standard output, for the tests.

Usage: inspect_checkpoint.py CHECKPOINT_H5AD
"""
import hashlib
import json
import sys

import anndata
import h5py
import numpy as np

checkpoint = anndata.read_h5ad(sys.argv[1])
obs = checkpoint.obs
groups = obs.groupby("sample", observed=True)
marked = obs["in_plot_subsample"].to_numpy()
with h5py.File(sys.argv[1], "r") as h5:
    found = []
    h5.visititems(lambda name, item: found.append((name, item.compression, item.shape)) if isinstance(item, h5py.Dataset) else None)
    keys = sorted(h5)
json.dump({
    "cells": checkpoint.n_obs,
    "genes": checkpoint.n_vars,
    "matrix": checkpoint.X is not None or any(k is not None for k in checkpoint.layers),
    "keys": keys,
    "uncompressed": [name for name, compression, shape in found if compression != "gzip" and shape and shape[0] > 100],
    "dtypes": {c: str(t) for c, t in obs.dtypes.items()},
    "unique_cells": bool(obs.index.is_unique),
    "index_name": obs.index.name,
    "per_sample": {
        str(s): {
            "called": len(g), "qc_pass": int(g["qc_pass"].sum()), "keep": int(g["keep"].sum()), "doublet_consensus": int(g["doublet_consensus"].sum()),
            "marked": int(g["in_plot_subsample"].sum()), "with_coordinates": int(np.isfinite(checkpoint.obsm["X_umap"][obs.index.get_indexer(g.index)]).all(axis=1).sum()),
        }
        for s, g in groups
    },
    "marked": int(marked.sum()),
    "marked_sha256": hashlib.sha256("\n".join(obs.index[marked]).encode()).hexdigest(),
    "obsm": {k: list(v.shape) for k, v in checkpoint.obsm.items()},
    "doublet_calls": {c: {str(k): int(v) for k, v in obs[c].value_counts(dropna=False).items()} for c in obs if c.endswith("_call")},
    "uns": {k: v.item() if hasattr(v, "item") else v for k, v in checkpoint.uns["magic"].items()},
}, sys.stdout)
