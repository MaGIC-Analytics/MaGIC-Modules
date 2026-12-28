#!/usr/bin/env python3
"""A synthetic capture with planted doublets, for the tests of SC_SCDBLFINDER and SC_DOUBLETSPY.

Usage (in an image with anndata): make_synthetic_capture.py ID FOLDER CELLS DOUBLETS SEED [WITHOUT_COUNTS]

Writes FOLDER/ID.filtered.h5ad in the form of SC_INGEST (the counts in X and layers["raw_counts"]),
FOLDER/ID.planted.tsv, the table of the planted doublets (column barcode), and prints as JSON the
planted barcodes and the barcodes without counts. Seeded: the same matrix on every run.

The cells are of six types, each with marker genes of its own over a common background of genes. A
planted doublet is the sum of the counts of two cells of different types, which are then not in the
capture as cells of their own. WITHOUT_COUNTS (default 0) further barcodes have no count.
"""
import json
import sys

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp

TYPES, MARKERS_PER_TYPE, OTHER_GENES = 6, 15, 510
MARKER_STRENGTH, COUNTS_PER_CELL = 6.0, 1200


def main(name, folder, cells, doublets, seed, without="0"):
    cells, doublets, without = int(cells), int(doublets), int(without)
    rng = np.random.default_rng(int(seed))
    markers = TYPES * MARKERS_PER_TYPE
    genes = [f"PHG{i + 1:04d}" for i in range(markers + OTHER_GENES)]
    profiles = np.tile(rng.gamma(0.5, 1.0, len(genes)), (TYPES, 1))
    profiles[:, :markers] = 0.02
    for t in range(TYPES):
        profiles[t, t * MARKERS_PER_TYPE:(t + 1) * MARKERS_PER_TYPE] = MARKER_STRENGTH
    profiles /= profiles.sum(axis=1, keepdims=True)

    def draw(types):
        depth = rng.lognormal(np.log(COUNTS_PER_CELL), 0.3, len(types))[:, None]
        return rng.poisson(profiles[types] * depth)

    first = rng.integers(0, TYPES, doublets)
    second = (first + rng.integers(1, TYPES, doublets)) % TYPES
    counts = np.vstack([
        draw(rng.integers(0, TYPES, cells - doublets - without)),
        draw(first) + draw(second),
        np.zeros((without, len(genes)), dtype=int),
    ])
    kind = np.repeat(["cell", "planted", "without_counts"], [cells - doublets - without, doublets, without])
    order = rng.permutation(cells)
    counts, kind = sp.csr_matrix(counts[order].astype(np.int32)), kind[order]
    barcodes = np.array([f"CELL{i + 1:05d}" for i in range(cells)])
    capture = anndata.AnnData(
        X=counts, obs=pd.DataFrame(index=pd.Index(barcodes, name="barcode")),
        var=pd.DataFrame({"gene_symbol": genes}, index=pd.Index(genes, name="gene_id")), layers={"raw_counts": counts.copy()},
    )
    capture.write_h5ad(f"{folder}/{name}.filtered.h5ad", compression="gzip")
    planted = [str(b) for b in barcodes[kind == "planted"]]
    with open(f"{folder}/{name}.planted.tsv", "w", encoding="utf-8") as handle:
        handle.write("\n".join(["barcode"] + planted) + "\n")
    json.dump({"planted": planted, "without_counts": [str(b) for b in barcodes[kind == "without_counts"]]}, sys.stdout)


if __name__ == "__main__":
    main(*sys.argv[1:])
