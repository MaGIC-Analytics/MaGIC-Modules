#!/usr/bin/env python3
"""Draws every figure of the figure code from the files of a bundle, as a notebook does, for the tests.

Usage: draw_figures.py FIGURE_CODE BUNDLE [HTML]

Prints as JSON, per interactive figure, its traces and the values of its bars or cells; the static
figures are drawn from the checkpoint and only counted. With HTML the figures are written to a page.
"""
import importlib.util
import json
import sys

import anndata
import pandas as pd

spec = importlib.util.spec_from_file_location("figure_code", sys.argv[1])
plots = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plots)
manifest = json.load(open(f"{sys.argv[2]}/manifest.json", encoding="utf-8"))
files = {a["kind"]: f"{sys.argv[2]}/{a['path']}" for a in manifest["artifacts"] if a["type"] != "plot"}
# as magic_read_tsv() of the notebooks reads them
tables = {k: pd.read_csv(f, sep="\t", na_values=["NA", ""], keep_default_na=False) for k, f in files.items() if f.endswith(".tsv")}
settings, seed = plots.plot_settings(), manifest["params"]["seed"]
figures = {
    "attrition": plots.attrition_interactive(tables["samples"], settings),
    "gates": plots.gates_interactive(tables["thresholds"], settings),
    "doublet_rates": plots.doublet_rates_interactive(tables["doublets"], settings),
    "ambient": plots.ambient_interactive(tables["ambient"], settings),
    "clusters": plots.clusters_interactive(tables["clusters"], settings),
    "n_counts": plots.metric_quantiles_interactive(tables["metric_quantiles"], "n_counts", settings),
}
checkpoint = anndata.read_h5ad(files["checkpoint"])
cells = plots.cells_of(checkpoint.obs, checkpoint.obsm["X_umap"])
static = [
    plots.attrition(tables["samples"], settings), plots.gates(tables["thresholds"], settings),
    plots.doublet_rates(tables["doublets"], settings), plots.ambient(tables["ambient"], settings), plots.clusters(tables["clusters"], settings),
    plots.metric_violins(cells, tables["thresholds"], settings), plots.counts_against_genes(cells, settings),
    plots.doublet_scores(cells, settings), plots.embedding_state(cells, settings), plots.embedding_clusters(cells, settings, seed),
]
facts = {name: [{k: t.get(k) for k in ("name", "type", "x", "y", "z", "median") if k in t} for t in json.loads(f.to_json())["data"]] for name, f in figures.items()}
json.dump({"static": len(static), "cells": len(cells), "interactive": facts}, sys.stdout)
if len(sys.argv) > 3:
    with open(sys.argv[3], "w", encoding="utf-8") as page:
        page.write("<html><body>" + "".join(f.to_html(full_html=False, include_plotlyjs=i == 0) for i, f in enumerate(figures.values())) + "</body></html>")
