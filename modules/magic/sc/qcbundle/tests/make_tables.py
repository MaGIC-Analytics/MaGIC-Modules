#!/usr/bin/env python3
"""Outputs of SC_QC and metrics.json files for synthetic samples, for the tests of SC_QCBUNDLE.

Usage: make_tables.py [--samples N] [--cells N] [--minimum N] [--ambient CAPTURE]
                      [--empty SAMPLE] [--unclustered SAMPLE]

Written to the working directory: per sample PRJ042_S101, PRJ042_S102, ... ID.qc.tsv.gz,
ID.embedding.tsv.gz, ID.qc_summary.json and ID.metrics.json (seeded). The first sample has half as many cells as the
others, which have --cells. About 6% of the cells fail a gate and 2% are consensus doublets, which are
removed. A sample with fewer kept cells than --minimum is dropped. The summary of the sample CAPTURE
says that its capture had an ambient summary. The sample of --empty has no called cell, and that of
--unclustered neither clusters nor coordinates.
"""
import argparse
import json

import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("--samples", type=int, default=3)
parser.add_argument("--cells", type=int, default=400)
parser.add_argument("--minimum", type=int, default=50)
parser.add_argument("--ambient")
parser.add_argument("--empty")
parser.add_argument("--unclustered")
args = parser.parse_args()

GATES = {
    "low_counts": ("n_counts", "lower"), "high_counts": ("n_counts", "upper"), "low_genes": ("n_genes", "lower"), "high_genes": ("n_genes", "upper"),
    "high_mito": ("pct_counts_mito", "upper"), "high_ribo": ("pct_counts_ribo", "upper"), "high_hb": ("pct_counts_hb", "upper"),
}
TOOLS = ("scdblfinder", "doubletdetection", "solo_or_scrublet")
rng = np.random.default_rng(42)


def write(table, path):
    table = table.copy()
    for column in table.columns:
        if table[column].dtype == bool:
            table[column] = np.where(table[column], "true", "false")
    table.to_csv(path, sep="\t", index=False)


for number in range(args.samples):
    sample, n = f"PRJ042_S{101 + number}", args.cells if number else args.cells // 2
    n = 0 if sample == args.empty else n
    cells = pd.DataFrame({"cell_id": [f"{sample}__CELL{i:07d}" for i in range(n)]})
    cells["barcode"] = [f"CELL{i:07d}" for i in range(n)]
    cells["sample"], cells["capture_id"], cells["pool_id"] = sample, sample, None
    cells["n_counts"] = rng.lognormal(8.5, 0.5, n).astype(int)
    cells["log1p_n_counts"] = np.log1p(cells["n_counts"]).round(6)
    cells["n_genes"] = (cells["n_counts"] ** 0.85).astype(int)
    cells["log1p_n_genes"] = np.log1p(cells["n_genes"]).round(6)
    for name, mean in (("mito", 6), ("ribo", 20), ("hb", 0.01), ("malat1", 4), ("intronic", 25)):
        cells[f"pct_counts_{name}"] = rng.gamma(4, mean / 4, n).round(6)
    cells["pct_counts_exogenous"], cells["n_counts_denoised"] = None, None
    cells["S_score"], cells["G2M_score"] = rng.normal(0, 0.1, n).round(6), rng.normal(0, 0.1, n).round(6)
    cells["phase"] = rng.choice(["G1", "S", "G2M"], n)
    fails = pd.DataFrame({gate: np.zeros(n, dtype=bool) for gate in ["ambient_emptied", *GATES]})
    fails["low_counts"] = rng.random(n) < 0.02
    fails["high_mito"] = (cells["pct_counts_mito"] > 12).to_numpy()
    for gate in fails:
        cells[f"fails_{gate}"] = fails[gate]
    cells["qc_pass"] = ~fails.any(axis=1)
    cells["qc_fail_reasons"] = [",".join(gate for gate in fails if row[gate]) for _, row in fails.iterrows()]
    votes, planted = np.zeros(n, dtype=int), rng.random(n) < 0.02
    for tool in TOOLS:
        score = np.where(planted, rng.uniform(0.6, 1, n), rng.beta(1, 8, n) * 0.5)
        cells[f"{tool}_score"], cells[f"{tool}_call"] = score, np.where(score > 0.5, "doublet", "singlet")
        votes += score > 0.5
    cells["third_caller"], cells["doublet_votes"], cells["doublet_consensus"] = "solo", votes, votes >= 2
    cells["keep"] = cells["qc_pass"] & ~cells["doublet_consensus"]
    write(cells, f"{sample}.qc.tsv.gz")

    cluster = rng.integers(0, 11, n)
    embedding = pd.DataFrame({"cell_id": cells["cell_id"], "leiden": cluster})
    embedding["UMAP_1"] = (8 * np.cos(cluster) + rng.normal(0, 1, n)).round(4)
    embedding["UMAP_2"] = (8 * np.sin(cluster) + rng.normal(0, 1, n)).round(4)
    for i in range(10):
        embedding[f"PC_{i + 1}"] = rng.normal(0, 3, n).round(4)
    if sample == args.unclustered:
        embedding[["leiden", "UMAP_1", "UMAP_2"]] = None
    write(embedding, f"{sample}.embedding.tsv.gz")

    left, attrition = np.ones(n, dtype=bool), [{"step": "called_cells", "cells": n, "removed": 0}]
    for step, removed in [*fails.items(), ("doublet_consensus", cells["doublet_consensus"])]:
        before = int(left.sum())
        left &= ~removed.to_numpy()
        attrition.append({"step": step, "cells": int(left.sum()), "removed": before - int(left.sum())})
    kept = int(cells["keep"].sum())
    metrics = ["n_counts", "n_genes", *(f"pct_counts_{m}" for m in ("mito", "ribo", "hb", "malat1", "intronic", "exogenous")), "n_counts_denoised", "S_score", "G2M_score"]
    medians = {
        which: {m: None if part[m].isna().all() else round(float(part[m].median()), 6) for m in metrics}
        for which, part in (("called", cells), ("kept", cells[cells["keep"]]))
    }
    summary = {
        "sample": sample, "status": "ok" if kept >= args.minimum else "dropped", "status_reason": None if kept >= args.minimum else "too_few_cells",
        "seed": 42, "assay_type": "scrna", "doublet_action": "filter", "min_cells_per_sample": args.minimum,
        "cells": {
            "called": n, "ambient_emptied": 0, "qc_pass": int(cells["qc_pass"].sum()), "consensus_doublets": int(cells["doublet_consensus"].sum()),
            "consensus_doublets_passing_qc": int((cells["doublet_consensus"] & cells["qc_pass"]).sum()), "kept": kept,
        },
        "attrition": attrition, "medians": medians, "qc_nmads": 5.0, "mad_constant": 1.0,
        "thresholds": {
            gate: {
                "metric": metric, "side": side, "hard": 12.0 if gate == "high_mito" else None, "hard_from": "option" if gate == "high_mito" else None,
                "mad": None, "applied": 12.0 if gate == "high_mito" else None, "applied_from": "option" if gate == "high_mito" else None,
                "cells_failing": int(fails[gate].sum()),
            }
            for gate, (metric, side) in GATES.items()
        },
        "embedding": {"clusters": int(embedding["leiden"].nunique())},
        "captures": [{
            "capture_id": sample, "pool_id": None, "called_cells": n, "doublets": None,
            "ambient": {"method": "cellbender", "skipped": False, "skip_reason": None, "warnings": []} if args.ambient == sample else None,
        }],
        "warnings": [],
    }
    with open(f"{sample}.qc_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle)
    with open(f"{sample}.metrics.json", "w", encoding="utf-8") as handle:
        json.dump({"capture_id": sample, "source": "cellranger", "species": "human", "cells": n, "warnings": [], "alignment": {}, "cell_calling": {}}, handle)
