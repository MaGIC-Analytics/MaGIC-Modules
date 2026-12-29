#!/usr/bin/env python3
"""A sample object for the tests of SC_QC, written to ID.sample.h5ad in the working directory.

Usage: edit_sample.py ID [SAMPLE_H5AD] [--drop_layers A,B] [--species other] [--cells N]
                      [--no_counts N] [--genes A,B] [--synthetic GENES] [--no_phase S|G2M]
                      [--listed A,B] [--high A,B]

From a given object: without some layers, as the object of a species without gene-name rules (its
name flags are then null), with its first N cells only, without any count in its first N cells, or
with the genes of the given symbols only.
Without an object, a synthetic sample of 120 cells and GENES genes (seeded): the S and G2M genes of
the image's lists among them (those of one phase, or all but the ones given as listed, under other
names; the ones given as high with the highest counts of the matrix), two groups of 60
cells with 20 genes of their own each, and counts of the one mitochondrial gene in the first 10 cells
only.
"""
import argparse
import json

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp

parser = argparse.ArgumentParser()
parser.add_argument("id")
parser.add_argument("sample", nargs="?")
parser.add_argument("--drop_layers", default="")
parser.add_argument("--species")
parser.add_argument("--cells", type=int)
parser.add_argument("--no_counts", type=int, default=0)
parser.add_argument("--genes")
parser.add_argument("--synthetic", type=int)
parser.add_argument("--no_phase")
parser.add_argument("--listed")
parser.add_argument("--high", default="")
args = parser.parse_args()
FLAGS = ["is_mito", "is_ribo", "is_hb", "is_malat1"]


def synthetic(genes):
    rng = np.random.default_rng(42)
    n = 120
    lists = pd.read_csv("/opt/magic/data/cell_cycle/cell_cycle_genes.tsv", sep="\t")
    lists = lists[lists["species"] == "human"]
    listed = args.listed.split(",") if args.listed else list(lists["gene"])
    cycle = [gene if phase != args.no_phase and gene in listed else f"NO-{gene}" for gene, phase in zip(lists["gene"], lists["phase"])]
    symbols = ["MT-ND1"] + cycle + [f"PHG{i:05d}" for i in range(genes - 1 - len(cycle))]
    rates = np.tile(rng.gamma(0.5, 1.0, genes), (n, 1))
    rates[:, -40:] = 0.1
    rates[: n // 2, -20:] = 4
    rates[n // 2:, -40:-20] = 4
    rates[:, 0] = 0
    rates[:10, 0] = 20
    rates[:, [s in args.high.split(",") for s in symbols]] = 60
    counts = sp.csr_matrix(rng.poisson(rates).astype(np.int32))
    var = pd.DataFrame({"gene_symbol": symbols}, index=[f"GENE{i:05d}" for i in range(genes)])
    for flag in FLAGS:
        var[flag] = pd.array([flag == "is_mito" and s.startswith("MT-") for s in symbols], dtype="boolean")
    var["is_exogenous"] = False
    barcodes = [f"CELL{i:03d}" for i in range(n)]
    obs = pd.DataFrame({"barcode": barcodes}, index=pd.Index([f"{args.id}__{b}" for b in barcodes], name="cell_id"))
    no_call = pd.Categorical([None] * n, categories=["doublet", "singlet"])
    obs["sample"], obs["capture_id"], obs["pool_id"] = args.id, args.id, pd.Categorical([None] * n, categories=[])
    for tool in ("scdblfinder", "doubletdetection", "solo_or_scrublet"):
        obs[f"{tool}_score"], obs[f"{tool}_call"] = np.nan, no_call
    obs["third_caller"], obs["doublet_votes"], obs["doublet_consensus"] = no_call, np.int32(0), False
    record = {"capture_id": args.id, "pool_id": None, "called_cells": n, "ambient": None, "doublets": None}
    facts = {
        "object": "sample", "species": "human", "counts_layer_for_de": "raw_counts", "denoised_counts_from": None,
        "doublet_calls_attached": False, "captures": json.dumps([record]),
    }
    return anndata.AnnData(X=counts, obs=obs, var=var, layers={"raw_counts": counts.copy()}, uns={"magic": facts})


adata = anndata.read_h5ad(args.sample) if args.sample else synthetic(args.synthetic)
adata.uns["magic"]["sample"] = args.id
for name in filter(None, args.drop_layers.split(",")):
    del adata.layers[name]
if args.species:
    adata.uns["magic"]["species"] = args.species
    for flag in FLAGS:
        adata.var[flag] = pd.array([None] * adata.n_vars, dtype="boolean")
if args.genes:
    adata = adata[:, adata.var["gene_symbol"].isin(args.genes.split(","))].copy()
if args.cells:
    adata = adata[: args.cells].copy()
if args.no_counts:
    kept = sp.diags((np.arange(adata.n_obs) >= args.no_counts).astype(np.int32))
    for name in [k for k in adata.layers if k is not None]:
        adata.layers[name] = sp.csr_matrix(kept @ adata.layers[name]).astype(np.int32)
adata.write_h5ad(f"{args.id}.sample.h5ad", compression="gzip")
