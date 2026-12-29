#!/usr/bin/env python3
"""The cell-cycle columns of a cell table against scanpy's own function, as JSON, for the tests.

Usage: compare_cell_cycle.py SAMPLE_H5AD QC_TSV_GZ SEED
"""
import json
import sys

import anndata
import numpy as np
import pandas as pd
import scanpy as sc

sample = anndata.read_h5ad(sys.argv[1])
table = pd.read_csv(sys.argv[2], sep="\t", index_col="cell_id")
own = anndata.AnnData(X=sample.layers["raw_counts"].astype(np.float32), obs=sample.obs[[]], var=sample.var[[]])
sc.pp.normalize_total(own, target_sum=1e4)
sc.pp.log1p(own)
lists = pd.read_csv("/opt/magic/data/cell_cycle/cell_cycle_genes.tsv", sep="\t")
lists = lists[lists["species"] == "human"]
symbols = sample.var["gene_symbol"].astype(str)
found = {phase: list(own.var_names[symbols.isin(lists.loc[lists["phase"] == phase, "gene"])]) for phase in ("S", "G2M")}
sc.tl.score_genes_cell_cycle(own, s_genes=found["S"], g2m_genes=found["G2M"], random_state=int(sys.argv[3]))
json.dump({
    "cells": own.n_obs,
    "same_cells": list(own.obs_names) == list(table.index),
    "largest_difference": max(float((own.obs[c] - table[c]).abs().max()) for c in ("S_score", "G2M_score")),
    "same_phases": bool((own.obs["phase"].astype(str) == table["phase"]).all()),
    "phases": int(table["phase"].nunique()),
    "spread": float(table["S_score"].std()),
}, sys.stdout)
