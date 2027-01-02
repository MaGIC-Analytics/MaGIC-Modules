#!/usr/bin/env python3
# SC_QCBUNDLE (magic): the quality control and the doublet calls of all samples of an analysis in one
# folder, <prefix>.qc_doublets: tables, figures, a checkpoint for a notebook and manifest.json. Reads
# the tables and summaries of SC_QC, the summaries of the ambient step and of SC_DOUBLETVOTE and the
# metrics.json of SC_INGEST; no count matrix is read or written.
#
# The checkpoint (.h5ad) has obs and obsm only. obs holds every called cell of every sample, so that a
# count made on it equals the tables; when the cells pass a limit, in_plot_subsample marks the ones
# the per-cell figures draw.
#
# When every sample is dropped the status is skipped, and everything is written all the same: the
# tables and figures describe the called cells and say why none was kept.
#
# A capture without an ambient step, or whose step gave no estimate, is told by "skipped": true in its
# summary. A figure that is null and one that the summary does not have are the same: unknown, and
# never 0.
#
# Template rule: this file holds no dollar sign and no backslash (chr() gives newline and tab).

import os
import sys

for _variable, _folder in (("NUMBA_CACHE_DIR", ".numba"), ("MPLCONFIGDIR", ".mpl"), ("CUPY_CACHE_DIR", ".cupy")):
    os.environ[_variable] = os.path.join(os.getcwd(), _folder)
    os.makedirs(os.environ[_variable], exist_ok=True)
# the figure code is a staged input: no bytecode beside it
sys.dont_write_bytecode = True

import argparse
import gc
import importlib.metadata
import importlib.util
import json
import platform
import shlex

import anndata
import numpy as np
import pandas as pd
import yaml

ANALYSIS = "${meta.id}"
PREFIX = "${prefix}"
PROCESS = "${task.process}"
ARGS_TEXT = r"""${task.ext.args ?: ''}"""
FILES = {
    "cells": "${cells}",
    "qc_summaries": "${qc_summaries}",
    "embeddings": "${embeddings}",
    "markers": "${markers}",
    "doublet_summaries": "${doublet_summaries}",
    "ambient_summaries": "${ambient_summaries}",
    "capture_metrics": "${capture_metrics}",
}
FIGURE_CODE = "${figure_code}"
CONVENTIONS = "${conventions}"

NL, TAB = chr(10), chr(9)
MODULE = "qc_doublets"
BUNDLE = f"{PREFIX}.{MODULE}"
BOOLEANS = ["qc_pass", "doublet_consensus", "keep"]
CATEGORIES = {
    "sample": None, "capture_id": None, "pool_id": None, "phase": ["G1", "S", "G2M"], "qc_fail_reasons": None,
    "scdblfinder_call": ["doublet", "singlet"], "doubletdetection_call": ["doublet", "singlet"],
    "solo_or_scrublet_call": ["doublet", "singlet"], "third_caller": ["scrublet", "solo"],
}
WHOLE = ["n_counts", "n_genes", "doublet_votes"]
QUANTILES = {"min": 0, "q05": 0.05, "q25": 0.25, "median": 0.5, "q75": 0.75, "q95": 0.95, "max": 1}
# metrics.json of a capture: the figures of the table with a row per capture
CAPTURE_FIGURES = [
    "source", "species", "chemistry_declared", "chemistry_detected", "cells", "barcodes", "total_counts", "median_counts_per_cell",
    "median_genes_per_cell", "features_rna",
]
REMOVAL_FIGURES = ["is_integer", "counts_before", "counts_after", "fraction_removed"]


class InputError(Exception):
    pass


def fail(text):
    raise InputError(text)


# --------------------------------------------------------------------------------- inputs
def by_id(name, key):
    """The JSON files of an input by the ID they name."""
    found = {}
    for path in FILES[name].split():
        with open(path, encoding="utf-8") as handle:
            content = json.load(handle)
        if content[key] in found:
            fail(f"two files of {name} belong to {content[key]}")
        found[content[key]] = content
    return dict(sorted(found.items()))


def by_sample(name, ending, samples, needed=True):
    """The tables of an input by sample, which their names begin with."""
    found = {}
    for path in FILES[name].split():
        file = os.path.basename(path)
        sample = file.removesuffix(ending)
        if file == sample or sample not in samples:
            fail(f"{file} among the {name} is not the {ending} of a sample with a QC summary")
        found[sample] = path
    lacking = [s for s in samples if s not in found]
    if lacking and (needed or found):
        fail(f"{len(lacking)} samples have no file among the {name}, for example {lacking[0]}")
    return found


def read_cells(sample, path, embedding_path, summary):
    """The cell table of a sample with the cluster and the coordinates of its cells."""
    text = {column: "str" for column in ["cell_id", "barcode", *CATEGORIES]}
    table = pd.read_csv(path, sep=TAB, dtype=text, na_values=[""], keep_default_na=False)
    for column in [c for c in table.columns if c in BOOLEANS or c.startswith("fails_")]:
        if len(table) and table[column].dtype != bool:
            fail(f"{path} has a value in {column} that is neither true nor false")
        table[column] = table[column].astype(bool)
    counts = summary["cells"]
    if len(table) != counts["called"] or table["keep"].sum() != counts["kept"] or table["doublet_consensus"].sum() != counts["consensus_doublets"]:
        fail(f"the cell table and the QC summary of {sample} do not count the same cells")
    embedding = pd.read_csv(embedding_path, sep=TAB, dtype={"cell_id": "str", "leiden": "str"}, na_values=[""], keep_default_na=False)
    if list(embedding["cell_id"]) != list(table["cell_id"]):
        fail(f"the cell table and the embedding of {sample} do not list the same cells")
    # empty when no gate failed, which is not a missing value
    table["qc_fail_reasons"] = table["qc_fail_reasons"].fillna("")
    return pd.concat([table.drop(columns="barcode"), embedding.drop(columns="cell_id")], axis=1)


def all_cells(samples, options_seed, limit):
    """obs of the checkpoint, one row per called cell of every sample, with its coordinates."""
    files = {name: by_sample(name, ending, samples) for name, ending in (("cells", ".qc.tsv.gz"), ("embeddings", ".embedding.tsv.gz"))}
    parts = [read_cells(s, files["cells"][s], files["embeddings"][s], samples[s]) for s in samples]
    # a sample without cells has columns without a type
    filled = [part for part in parts if len(part)] or parts[:1]
    cells = pd.concat(filled, ignore_index=True)
    del parts, filled
    obs = cells.set_index("cell_id")
    if obs.index.has_duplicates:
        fail(f"the cell {obs.index[obs.index.duplicated()][0]} is in two cell tables")
    for column, known in CATEGORIES.items():
        obs[column] = pd.Categorical(obs[column], categories=known if known else sorted(obs[column].dropna().unique()))
    obs["leiden"] = pd.Categorical(obs["leiden"], categories=sorted(obs["leiden"].dropna().unique(), key=int))
    for column in WHOLE:
        obs[column] = obs[column].astype("int64" if column == "n_counts" else "int32")
    for column in obs.columns:
        if column not in CATEGORIES and column not in WHOLE and column != "leiden" and obs[column].dtype != bool:
            obs[column] = obs[column].astype("float64")
    coordinates = {
        "X_umap": obs[["UMAP_1", "UMAP_2"]].to_numpy(dtype=np.float32),
        "X_pca": obs[[c for c in obs.columns if c.startswith("PC_")]].to_numpy(dtype=np.float32),
    }
    obs = obs.drop(columns=[c for c in obs.columns if c.startswith(("UMAP_", "PC_"))])
    obs["in_plot_subsample"] = plot_subsample(obs["sample"], limit, options_seed)
    return obs, coordinates


def plot_subsample(sample, limit, seed):
    """True for the cells the per-cell figures draw: all of them up to the limit; above it that many,
    drawn at random from each sample in proportion to its cells."""
    marked = np.ones(len(sample), dtype=bool)
    if len(sample) <= limit:
        return marked
    marked[:] = False
    sizes = sample.value_counts(sort=False).sort_index()
    exact = sizes * limit / len(sample)
    take = np.floor(exact).astype(int)
    # the largest remainders fill the limit
    for name in (exact - take).sort_values(ascending=False, kind="stable").index[: limit - take.sum()]:
        take[name] += 1
    rng = np.random.default_rng(seed)
    codes = sample.cat.codes.to_numpy()
    for code, name in enumerate(sample.cat.categories):
        marked[rng.choice(np.flatnonzero(codes == code), size=take[name], replace=False)] = True
    return marked


# ---------------------------------------------------------------------------------- tables
def share(part, whole):
    return round(part / whole, 6) if whole else None


def sample_tables(summaries, pages):
    """One row per sample, one per sample and gate, and the medians. pages: the samples of each page of
    the figures with a panel per sample."""
    page_of = {sample: number for number, page in enumerate(pages, start=1) for sample in page}
    samples, attrition, thresholds, medians, dropped = [], [], [], [], []
    for sample, s in summaries.items():
        cells = s["cells"]
        called = cells["called"]
        samples.append({
            "sample": sample, "status": s["status"], "status_reason": s["status_reason"],
            "captures": ",".join(c["capture_id"] for c in s["captures"]),
            "cells_called": called, "cells_qc_pass": cells["qc_pass"], "cells_kept": cells["kept"], "fraction_kept": share(cells["kept"], called),
            "consensus_doublets": cells["consensus_doublets"], "fraction_consensus_doublets": share(cells["consensus_doublets"], called),
            "ambient_emptied": cells["ambient_emptied"],
            **{f"median_{m}_kept": s["medians"]["kept"][m] for m in ("n_counts", "n_genes", "pct_counts_mito")},
            "clusters": s["embedding"]["clusters"], "panels_drawn": sample in page_of, "panel_page": page_of.get(sample),
        })
        for step in s["attrition"]:
            attrition.append({"sample": sample, **step, "fraction_left": share(step["cells"], called)})
        failing = {"ambient_emptied": cells["ambient_emptied"], **{gate: t["cells_failing"] for gate, t in s["thresholds"].items()}}
        for gate, number in failing.items():
            t = s["thresholds"].get(gate, {})
            thresholds.append({
                "sample": sample, "gate": gate, **{key: t.get(key) for key in ("metric", "side", "hard", "hard_from")}, "mad_bound": t.get("mad"),
                "applied": t.get("applied"), "applied_from": t.get("applied_from"), "cells_failing": number, "fraction_failing": share(number, called),
            })
        for which, values in s["medians"].items():
            medians.append({"sample": sample, "cells": which, "n_cells": called if which == "called" else cells["kept"], **values})
        if s["status"] != "ok":
            worst = max(s["attrition"][1:], key=lambda step: step["removed"])
            dropped.append({
                "sample": sample, "stage": "qc", "reason": s["status_reason"], "cells_called": called, "cells_qc_pass": cells["qc_pass"],
                "cells_kept": cells["kept"], "min_cells_per_sample": s["min_cells_per_sample"],
                "largest_loss": worst["step"] if worst["removed"] else None, "largest_loss_cells": worst["removed"],
            })
    columns = ["sample", "stage", "reason", "cells_called", "cells_qc_pass", "cells_kept", "min_cells_per_sample", "largest_loss", "largest_loss_cells"]
    return {
        "samples": pd.DataFrame(samples), "attrition": pd.DataFrame(attrition), "thresholds": pd.DataFrame(thresholds),
        "medians": pd.DataFrame(medians), "dropped_samples": pd.DataFrame(dropped, columns=columns),
    }


def doublet_table(summaries, captures):
    """One row per capture and caller, and one for the consensus."""
    rows = []
    for capture in captures:
        s = summaries.get(capture)
        if s is None:
            rows.append({"capture_id": capture, "caller": "consensus", "ran": False, "skip_reason": "doublets_not_called"})
            continue
        shared = {"cells": s["cells"], "expected_rate": s["expected_rate"], "third_caller": s["third_caller"], "solo_min_cells": s["solo_min_cells"], "device": s["device"]}
        for caller, c in s["callers"].items():
            figures = {key: c[key] for key in ("skip_reason", "doublets", "doublet_rate", "cells_not_scored")}
            rows.append({"capture_id": capture, "caller": caller, "ran": not c["skipped"], **figures, **shared})
        consensus = s["consensus"] or {}
        rows.append({
            "capture_id": capture, "caller": "consensus", "ran": bool(consensus) and consensus["callers_that_ran"] >= consensus["votes_needed"],
            "skip_reason": s["skip_reason"], "doublets": consensus.get("doublets"), "doublet_rate": consensus.get("doublet_rate"), **shared,
        })
    columns = ["capture_id", "caller", "ran", "skip_reason", "cells", "doublets", "doublet_rate", "expected_rate", "cells_not_scored", "third_caller", "solo_min_cells", "device"]
    return pd.DataFrame(rows, columns=columns)


def ambient_table(summaries, captures):
    """One row per capture. A skipped step removed nothing that could be measured: its figures are null
    whoever wrote the summary."""
    rows = []
    for capture in captures:
        s = summaries.get(capture) or {}
        row = {"capture_id": capture, "method": s.get("method"), "skipped": s.get("skipped"), "skip_reason": s.get("skip_reason")}
        if s and s["skipped"] is not True:
            row.update({key: s.get(key) for key in REMOVAL_FIGURES})
            row.update({f"fraction_removed_{key}_cell": value for key, value in (s.get("fraction_removed_per_cell") or {}).items()})
        rows.append(row)
    columns = ["capture_id", "method", "skipped", "skip_reason", *REMOVAL_FIGURES, *(f"fraction_removed_{key}_cell" for key in ("min", "median", "max"))]
    return pd.DataFrame(rows, columns=columns)


def capture_tables(metrics):
    """The counts of every capture, and the figures of its aligner and cell calling, which differ from
    one source to the other, as one row per figure."""
    figures = [
        {"capture_id": capture, "block": block, "figure": name, "value": value}
        for capture, m in metrics.items() for block in ("alignment", "cell_calling") for name, value in (m.get(block) or {}).items()
        if value is None or isinstance(value, (str, int, float))
    ]
    return {
        "captures": pd.DataFrame([{"capture_id": capture, **{name: m.get(name) for name in CAPTURE_FIGURES}} for capture, m in metrics.items()]),
        "capture_metrics": pd.DataFrame(figures, columns=["capture_id", "block", "figure", "value"]),
    }


def cell_aggregates(obs, metrics):
    """What the interactive figures need of the cells: quantiles per sample, and the clusters."""
    quantiles, clusters = [], []
    for sample in obs["sample"].cat.categories:
        own = obs[(obs["sample"] == sample).to_numpy()]
        for which, cells in (("called", own), ("kept", own[own["keep"].to_numpy()])):
            for metric in metrics:
                values = cells[metric].dropna().to_numpy(dtype=float)
                if values.size:
                    numbers = np.quantile(values, list(QUANTILES.values())).round(6)
                    quantiles.append({"sample": sample, "metric": metric, "cells": which, "n_cells": values.size, **dict(zip(QUANTILES, numbers))})
        for cluster, cells in own.groupby("leiden", observed=True):
            doublet, passed = cells["doublet_consensus"], cells["qc_pass"]
            clusters.append({
                "sample": sample, "cluster": cluster, "cells": len(cells), "failed_qc": int((~passed).sum()), "consensus_doublets": int(doublet.sum()),
                "doublets_passing_qc": int((doublet & passed).sum()), "kept": int(cells["keep"].sum()), "fraction_kept": share(cells["keep"].sum(), len(cells)),
                **{f"median_{m}": round(float(cells[m].median()), 6) for m in ("n_counts", "n_genes", "pct_counts_mito")},
            })
    return {
        "metric_quantiles": pd.DataFrame(quantiles, columns=["sample", "metric", "cells", "n_cells", *QUANTILES]),
        "clusters": pd.DataFrame(clusters, columns=[
            "sample", "cluster", "cells", "failed_qc", "consensus_doublets", "doublets_passing_qc", "kept", "fraction_kept", "median_n_counts",
            "median_n_genes", "median_pct_counts_mito",
        ]),
    }


def marker_table(samples):
    files = by_sample("markers", ".markers.tsv", samples, needed=False)
    tables = [pd.read_csv(path, sep=TAB, dtype="str", na_values=[""], keep_default_na=False) for path in files.values()]
    return pd.concat([t.assign(sample=s)[["sample", *t.columns]] for s, t in zip(files, tables)]) if files else None


# -------------------------------------------------------------------------------- warnings
def located(code, where):
    """A warning code with the sample or the capture it is about, before any detail it had."""
    name, _, detail = code.partition(":")
    return ":".join(filter(None, (name, where, detail)))


def collect_warnings(summaries, ambient, doublets, metrics, captures):
    """The warnings of every step, each with its capture or sample. A capture that went on without ambient removal
    is always among them."""
    found = []
    for sample, s in summaries.items():
        if s["status"] != "ok":
            found.append(f"sample_dropped:{sample}:{s['status_reason']}")
    for capture in captures:
        a, d = ambient.get(capture), doublets.get(capture)
        for step in (metrics[capture], a, d):
            found += [located(code, capture) for code in (step or {}).get("warnings") or []]
        if a is None:
            found.append(f"ambient_not_recorded:{capture}")
        elif a["skipped"] is True and a["skip_reason"] not in (a.get("warnings") or []):
            found.append(f"ambient_not_run:{capture}:{a['skip_reason']}")
    for sample, s in summaries.items():
        of_captures = {code for c in s["captures"] for part in ("ambient", "doublets") if c[part] for code in c[part]["warnings"]}
        found += [located(code, sample) for code in s["warnings"] if code not in of_captures]
    return list(dict.fromkeys(found))


# ---------------------------------------------------------------------------------- bundle
def page_marks(page):
    """What a page of a figure adds to its artifact ID and to its file name: nothing on page 1."""
    return ("", "") if page == 1 else (f".page{page}", f"_page{page}")


class Bundle:
    def __init__(self):
        self.artifacts = []
        for folder in ("tables", "plots", "data"):
            os.makedirs(f"{BUNDLE}/{folder}", exist_ok=True)

    def add(self, kind, type_, format_, folder, section, title, caption, page=1):
        in_id, in_name = page_marks(page)
        path = f"{folder}/{PREFIX}.{kind}{in_name}.{format_}"
        self.artifacts.append({
            "id": f"{MODULE}.{kind}{in_id}" + (f".{format_}" if type_ == "plot" else ""), "type": type_, "format": format_, "path": path,
            "section": section, "kind": kind, "contrast_id": None, "title": title, "caption": caption,
        })
        return f"{BUNDLE}/{path}"

    def table(self, kind, table, section, title, caption):
        write_table(table, self.add(kind, "table", "tsv", "tables", section, title, caption))

    def figure(self, kind, figure, settings, section, title, caption, page=1):
        # without dates two runs give the same files
        for format_, metadata in (("png", {"Software": None}), ("pdf", {"CreationDate": None, "ModDate": None})):
            figure.savefig(self.add(kind, "plot", format_, "plots", section, title, caption, page), dpi=settings["dpi"], metadata=metadata)


def write_table(table, path):
    """Tab-separated; empty for null, true and false for Booleans, whole numbers without a point."""
    table = table.copy()
    for column in table.columns:
        values = [None if pd.isna(v) else v for v in table[column].astype(object)]
        if values and all(v is None or isinstance(v, (bool, np.bool_)) for v in values):
            table[column] = pd.Series([None if v is None else str(bool(v)).lower() for v in values], index=table.index, dtype=object)
        elif table[column].dtype.kind in "fO" and all(v is None or (isinstance(v, (int, float, np.number)) and float(v).is_integer()) for v in values):
            table[column] = pd.Series([None if v is None else str(int(v)) for v in values], index=table.index, dtype=object)
    table.to_csv(path, sep=TAB, index=False, lineterminator=NL)


def one_value(summaries, key):
    """An option of SC_QC as it was given; the values joined when samples had different ones."""
    values = list(dict.fromkeys(s[key] for s in summaries.values()))
    return values[0] if len(values) == 1 else ",".join(str(v) for v in values)


def load_figure_code():
    spec = importlib.util.spec_from_file_location("magic_sc_qc_plots", FIGURE_CODE)
    code = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(code)
    return code


def draw(bundle, plots, tables, obs, umap, settings, seed, pages):
    """The static figures. The per-cell ones need cells; a figure with a panel per sample is written once
    for each page of samples."""
    cells = plots.cells_of(obs, umap)
    n = sum(len(page) for page in pages)

    def paged(kind, draw_samples, section, title, caption):
        if len(pages) == 1:
            bundle.figure(kind, draw_samples(None), settings, section, title, caption)
            return
        last = 0
        for number, page in enumerate(pages, start=1):
            first, last = last + 1, last + len(page)
            span = f"sample {first} of {n}" if first == last else f"samples {first} to {last} of {n}"
            bundle.figure(kind, draw_samples(page), settings, section, f"{title}: {span}", caption, number)
            # a figure is full of reference cycles: without this the pages of a large cohort pile up in memory
            gc.collect()

    subsample = "" if len(cells) == len(obs) else f" {len(cells):,} of {len(obs):,} cells are drawn."
    on_top = " Cells that are not kept are drawn on top, and larger in a sample of 1,000 cells or more."
    unrelated = " Each sample has an embedding of its own, made before any filter: neither the coordinates nor the clusters of two samples are related."
    bundle.figure(
        "attrition", plots.attrition(tables["samples"], settings), settings, "qc", "Cells kept per sample",
        "Called cells of each sample: kept, failed in a quality gate, or removed as consensus doublets. The percentage is that of the called cells.",
    )
    if len(obs):
        bundle.figure(
            "gates", plots.gates(tables["thresholds"], settings), settings, "qc", "Cells failing each gate",
            "Percentage of the called cells of a sample that fail a gate. A cell that fails several gates counts in each.",
        )
        paged(
            "metric_violins", lambda page: plots.metric_violins(cells, tables["thresholds"], settings, page), "qc", "Quality metrics of the called cells",
            "Distribution of each metric over the called cells, before any filter. Points are medians, dashed lines the limits that were applied." + subsample,
        )
        paged(
            "counts_genes", lambda page: plots.counts_against_genes(cells, settings, page), "qc", "Genes against counts per cell",
            "Every point is a called cell, colored by what became of it. A consensus doublet that fails a gate counts as failed." + on_top + subsample,
        )
        paged(
            "embedding_state", lambda page: plots.embedding_state(cells, settings, page), "qc", "Preliminary UMAP: what the filter removes",
            "Called cells colored by what became of them." + on_top + unrelated + subsample,
        )
        paged(
            "embedding_clusters", lambda page: plots.embedding_clusters(cells, settings, seed, page), "qc", "Preliminary UMAP: clusters",
            "Called cells colored by preliminary Leiden cluster." + unrelated + subsample,
        )
    if len(tables["clusters"]):
        paged(
            "clusters", lambda page: plots.clusters(tables["clusters"], settings, page), "qc", "Cells kept per preliminary cluster",
            "Cells of each preliminary cluster by what became of them. A cluster removed almost entirely may represent damaged cells or debris, or a cell population sensitive to the applied thresholds.",
        )
    bundle.figure(
        "ambient", plots.ambient(tables["ambient"], settings), settings, "qc", "Ambient RNA removed per capture",
        "Percentage of the counts of the called cells that the ambient step removed. A capture without a bar gives the reason.",
    )
    if len(obs):
        paged(
            "doublet_scores", lambda page: plots.doublet_scores(cells, settings, page), "doublets", "Doublet scores",
            "Scores of each caller over the called cells, by its own call. The scales of two callers are not comparable." + subsample,
        )
    bundle.figure(
        "doublet_rates", plots.doublet_rates(tables["doublets"], settings), settings, "doublets", "Doublets called per capture",
        "Percentage of the scored cells that a caller calls doublets, and of the called cells for the consensus (two votes or more), beside the rate expected for the number of called cells.",
    )


TABLES = {
    "samples": ("qc", "Samples", "One row per sample: status, cells called, passing the gates and kept, doublets, medians of the kept cells, and whether the figures with a panel per sample show it."),
    "attrition": ("qc", "Attrition", "Cells left after each gate in turn, and after the doublets, per sample. A cell counts at the first gate it fails."),
    "thresholds": ("qc", "Thresholds", "Per sample and gate: the hard limit and where it came from, the MAD bound, the limit that was applied, and the called cells that fail."),
    "medians": ("qc", "Medians", "Medians of every metric over the called and over the kept cells of each sample. Percentages are of the counts of a cell."),
    "metric_quantiles": ("qc", "Quantiles of the metrics", "Minimum, 5th, 25th, 50th, 75th and 95th percentile and maximum per sample and metric, for the called and for the kept cells."),
    "clusters": ("qc", "Preliminary clusters", "Cells of each preliminary cluster of a sample: failed, doublets, kept, and medians. The clusters of two samples are not related."),
    "dropped_samples": ("qc", "Dropped samples", "Samples left with fewer cells than the minimum, with the step that removed most cells. No row when every sample is kept."),
    "ambient": ("qc", "Ambient RNA removal", "Per capture the method, or why no counts were removed, and the fraction of the counts that was removed. Empty figures are unknown, not 0."),
    "captures": ("qc", "Captures", "Per capture the source of the counts, the chemistry, the called cells, and medians before any filter."),
    "capture_metrics": ("qc", "Alignment and cell calling", "The figures the aligner reports for each capture, under its own names."),
    "markers": ("markers", "Marker genes of the preliminary clusters", "The genes with the highest Wilcoxon score of each preliminary cluster against the other cells of its sample."),
    "doublets": ("doublets", "Doublet calls", "Per capture and caller, and for the consensus: whether it ran, the doublets it calls and their rate, beside the rate expected for the number of called cells. Nothing was changed to meet the expected rate."),
}


def main():
    parser = argparse.ArgumentParser(prog="SC_QCBUNDLE", add_help=False, allow_abbrev=False)
    parser.add_argument("--seed", type=int, default=42)
    options = parser.parse_args(shlex.split(ARGS_TEXT))
    if options.seed < 0:
        parser.error(f"argument --seed: a whole number of 0 or more is expected; got '{options.seed}'")
    conventions = None
    if CONVENTIONS:
        with open(CONVENTIONS, encoding="utf-8") as handle:
            conventions = yaml.safe_load(handle)
    plots = load_figure_code()
    settings = plots.plot_settings(conventions)

    summaries = by_id("qc_summaries", "sample")
    if not summaries:
        fail("no QC summary is given")
    ambient, doublets, metrics = by_id("ambient_summaries", "capture_id"), by_id("doublet_summaries", "capture_id"), by_id("capture_metrics", "capture_id")
    captures = sorted({c["capture_id"] for s in summaries.values() for c in s["captures"]})
    for s in summaries.values():
        for c in s["captures"]:
            for what, files, needed in (("ambient summary", ambient, c["ambient"]), ("doublet summary", doublets, c["doublets"]), ("metrics.json", metrics, True)):
                if needed and c["capture_id"] not in files:
                    fail(f"the {what} of the capture {c['capture_id']} is not given")

    obs, coordinates = all_cells(summaries, options.seed, settings["max_cells"])
    with_cells = [sample for sample, s in summaries.items() if s["cells"]["called"]]
    pages = plots.panel_pages(with_cells, settings)
    tables = {
        **sample_tables(summaries, pages), "doublets": doublet_table(doublets, captures), "ambient": ambient_table(ambient, captures),
        **capture_tables({c: metrics[c] for c in captures}), **cell_aggregates(obs, plots.METRICS),
    }
    markers = marker_table(summaries)
    if markers is not None:
        tables["markers"] = markers

    warnings = collect_warnings(summaries, ambient, doublets, metrics, captures)
    plotted = int(obs["in_plot_subsample"].sum())
    if plotted < len(obs):
        warnings.append(f"plot_subsample:{plotted} of {len(obs)} cells")

    bundle = Bundle()
    for kind, (section, title, caption) in TABLES.items():
        if kind in tables:
            bundle.table(kind, tables[kind], section, title, caption)
    draw(bundle, plots, tables, obs, coordinates["X_umap"], settings, options.seed, pages)
    checkpoint = anndata.AnnData(obs=obs, obsm=coordinates, uns={"magic": {
        "object": "qc_checkpoint", "analysis_id": ANALYSIS, "seed": options.seed, "embedding": "per sample, preliminary",
    }})
    path = bundle.add("checkpoint", "data", "h5ad", "data", "qc", "Notebook checkpoint", (
        "Every called cell with its metrics, gates, doublet calls and preliminary cluster (obs) and its preliminary coordinates (obsm). "
        "No counts. in_plot_subsample marks the cells the per-cell figures draw."
    ))
    checkpoint.write_h5ad(path, compression="gzip")

    write_table(tables["samples"], f"{PREFIX}.qc_samples.tsv")
    write_table(tables["dropped_samples"], f"{PREFIX}.dropped_samples.tsv")
    kept_samples = sum(s["status"] == "ok" for s in summaries.values())
    manifest = {
        "schema_version": "1.2",
        "module": MODULE,
        "analysis_id": ANALYSIS,
        "status": "ok" if kept_samples else "skipped",
        "status_reason": None if kept_samples else "too_few_cells",
        "params": {
            "seed": options.seed,
            "max_plot_cells": settings["max_cells"],
            "max_sample_panels": settings["max_sample_panels"],
            **{key: one_value(summaries, key) for key in ("assay_type", "doublet_action", "min_cells_per_sample", "qc_nmads", "mad_constant")},
            "qc_seed": one_value(summaries, "seed"),
        },
        "artifacts": bundle.artifacts,
        "metrics": {
            "n_samples": len(summaries), "n_samples_kept": kept_samples, "n_samples_dropped": len(summaries) - kept_samples, "n_captures": len(captures),
            "n_cells_called": len(obs), "n_cells_qc_pass": int(obs["qc_pass"].sum()), "n_cells_kept": int(obs["keep"].sum()),
            "n_consensus_doublets": int(obs["doublet_consensus"].sum()), "n_cells_plotted": plotted,
        },
        "warnings": warnings,
    }
    with open(f"{BUNDLE}/manifest.json", "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, allow_nan=False)
        handle.write(NL)
    for code in warnings:
        print(f"SC_QCBUNDLE WARNING: analysis {ANALYSIS}: {code}", file=sys.stderr)
    print(f"SC_QCBUNDLE: {len(summaries)} samples, {len(obs)} called cells, {manifest['metrics']['n_cells_kept']} kept; status {manifest['status']}")

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write(f'"{PROCESS}":{NL}    python: {platform.python_version()}{NL}')
        for tool in ("matplotlib", "anndata", "numpy", "pandas"):
            handle.write(f"    {tool}: {importlib.metadata.version(tool)}{NL}")


if __name__ == "__main__":
    try:
        main()
    except InputError as problem:
        sys.exit(f"SC_QCBUNDLE: analysis {ANALYSIS}: {problem}")
