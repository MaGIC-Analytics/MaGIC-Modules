#!/usr/bin/env python3
"""Facts about the figures of a bundle that are written in pages of samples, as JSON on standard output, for
the tests: per kind its pages in the order of the manifest.

Usage: inspect_pages.py FIGURE_CODE BUNDLE

Each page is drawn again from the checkpoint and the tables of the bundle, for the samples the column
panel_page gives it. `samples` are the names written on that figure, `same` says whether the PNG of the
bundle is this figure, pixel for pixel. Pages are paired with their PDF by ID and by file name.
"""
import importlib.util
import io
import json
import sys

import anndata
import numpy as np
import pandas as pd
from matplotlib.image import imread

spec = importlib.util.spec_from_file_location("figure_code", sys.argv[1])
plots = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plots)
bundle = sys.argv[2]
with open(f"{bundle}/manifest.json", encoding="utf-8") as handle:
    manifest = json.load(handle)
files = {a["kind"]: f"{bundle}/{a['path']}" for a in manifest["artifacts"] if a["type"] != "plot"}
tables = {k: pd.read_csv(files[k], sep="\t", na_values=["NA", ""], keep_default_na=False) for k in ("samples", "thresholds", "clusters")}
checkpoint = anndata.read_h5ad(files["checkpoint"])
cells = plots.cells_of(checkpoint.obs, checkpoint.obsm["X_umap"])
settings, seed = plots.plot_settings({"figures": {"embedding": {"max_samples": manifest["params"]["max_sample_panels"]}}}), manifest["params"]["seed"]
on_page = tables["samples"].dropna(subset=["panel_page"]).groupby("panel_page", sort=True)["sample"].agg(list)
draw = {
    "metric_violins": lambda s: plots.metric_violins(cells, tables["thresholds"], settings, s),
    "counts_genes": lambda s: plots.counts_against_genes(cells, settings, s),
    "embedding_state": lambda s: plots.embedding_state(cells, settings, s),
    "embedding_clusters": lambda s: plots.embedding_clusters(cells, settings, seed, s),
    "clusters": lambda s: plots.clusters(tables["clusters"], settings, s),
    "doublet_scores": lambda s: plots.doublet_scores(cells, settings, s),
}


def names_on(kind, figure):
    """The samples of a figure: the places of an axis, or the titles of the panels."""
    if kind == "metric_violins":
        return [label.get_text() for label in figure.axes[-1].get_xticklabels()]
    return list(dict.fromkeys(ax.get_title(loc="left").split(":")[0] for ax in figure.axes if ax.axison))


facts = {}
for kind, function in draw.items():
    own = [a for a in manifest["artifacts"] if a["kind"] == kind and a["type"] == "plot"]
    facts[kind] = []
    for number, png in enumerate([a for a in own if a["format"] == "png"], start=1):
        pdf = own[own.index(png) + 1]
        figure, image = function(on_page[number]), io.BytesIO()
        figure.savefig(image, format="png", dpi=settings["dpi"])
        image.seek(0)
        facts[kind].append({
            "id": png["id"], "path": png["path"], "title": png["title"], "caption": png["caption"], "samples": names_on(kind, figure),
            "pdf": [pdf["id"], pdf["path"]] == [png[k].removesuffix("png") + "pdf" for k in ("id", "path")] and pdf["title"] == png["title"],
            "same": bool(np.array_equal(imread(image), imread(f"{bundle}/{png['path']}"))),
        })
json.dump(facts, sys.stdout)
