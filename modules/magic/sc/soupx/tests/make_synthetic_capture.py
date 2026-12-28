#!/usr/bin/env python3
"""A synthetic capture with a planted ambient share, for the SC_SOUPX test of SoupX's own estimate.

Usage (in an image with anndata): make_synthetic_capture.py ID FOLDER SHARE

Writes FOLDER/ID.filtered.h5ad (the cells) and FOLDER/ID.raw.h5ad (cells and empty droplets), with the
counts in X as a delivered .h5ad has them, and prints as JSON the ambient share of the cells'
counts, planted and as drawn. SHARE is the planted one. Seeded: the same matrices on every run.

Six cell types share a background of genes; each type has marker genes that no other type
expresses and that are strong enough to stand out in the ambient profile, which is what SoupX
estimates the ambient share from. The ambient profile is the sum of all cells.
"""
import json
import sys

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp

SEED = 42
TYPES, CELLS_PER_TYPE, EMPTY_DROPLETS = 6, 20, 400
MARKERS_PER_TYPE, OTHER_GENES = 5, 570
MARKER_STRENGTH = 12.0
COUNTS_PER_CELL, COUNTS_PER_EMPTY = 300, 40


def main(name, folder, share):
    share = float(share)
    rng = np.random.default_rng(SEED)
    markers = TYPES * MARKERS_PER_TYPE
    genes = [f"PHG{i + 1:04d}" for i in range(markers + OTHER_GENES)]
    profiles = np.zeros((TYPES, len(genes)))
    profiles[:, markers:] = rng.gamma(2.0, 0.3, OTHER_GENES)
    for t in range(TYPES):
        profiles[t, t * MARKERS_PER_TYPE:(t + 1) * MARKERS_PER_TYPE] = MARKER_STRENGTH
    profiles /= profiles.sum(axis=1, keepdims=True)

    cell_type = np.repeat(np.arange(TYPES), CELLS_PER_TYPE)
    depth = rng.lognormal(np.log(COUNTS_PER_CELL), 0.3, cell_type.size)[:, None]
    ambient = (profiles[cell_type] * depth).sum(axis=0)
    ambient /= ambient.sum()
    own = rng.poisson(profiles[cell_type] * depth * (1 - share))
    added = rng.poisson(ambient * depth * share)
    empty = rng.poisson(ambient * rng.lognormal(np.log(COUNTS_PER_EMPTY), 0.2, EMPTY_DROPLETS)[:, None])

    counts = sp.csr_matrix(np.vstack([own + added, empty]).astype(np.int32))
    barcodes = [f"CELL{i + 1:04d}" for i in range(cell_type.size)] + [f"EMPTY{i + 1:04d}" for i in range(EMPTY_DROPLETS)]
    raw = anndata.AnnData(
        X=counts, obs=pd.DataFrame(index=barcodes),
        var=pd.DataFrame({"gene_id": genes, "gene_symbol": genes}, index=genes),
    )
    raw.write_h5ad(f"{folder}/{name}.raw.h5ad", compression="gzip")
    raw[: cell_type.size].copy().write_h5ad(f"{folder}/{name}.filtered.h5ad", compression="gzip")
    json.dump({"planted": share, "drawn": float(added.sum() / (own + added).sum())}, sys.stdout)


if __name__ == "__main__":
    main(*sys.argv[1:4])
