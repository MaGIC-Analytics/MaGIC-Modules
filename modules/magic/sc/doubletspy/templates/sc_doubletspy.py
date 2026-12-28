#!/usr/bin/env python3
# SC_DOUBLETSPY (magic): doublets of one capture called on the unmodified counts of the called cells
# by DoubletDetection and by a third caller: SOLO on the GPU, or Scrublet on the CPU and for a
# capture with fewer cells than SOLO needs (--solo_min_cells). Writes <prefix>.doubletspy.tsv, one row
# per called cell with the score and call of each tool, and <prefix>.doubletspy_summary.json. The
# input object is only read and nothing is filtered.
#
# The clusters of DoubletDetection come from PhenoGraph with its Leiden algorithm and a seed.
# PhenoGraph's default, Louvain, is an external program that takes its seed from the clock, and
# that ends with a segmentation fault in this image.
#
# scVI and SOLO train without their last incomplete batch (drop_last): batch normalisation cannot
# train on a batch of one cell. The share of the training cells is given for the same reason;
# without it scvi-tools moves such a remainder to the validation cells by itself. A capture whose
# training cells do not fill one batch (fewer than 142 cells) leaves scVI untrained without an error;
# with a floor set that low, such a SOLO counts as a failed estimate. The scores of SOLO come from a pass over all cells and miss none.
#
# No caller is given the doublet rate of the capture. A caller that calls more than half of the
# cells is reported with the warning most_cells_called; its calls stay as they are.
#
# How each caller can end:
#   - with scores and calls;
#   - without called cells: no row, no model run;
#   - with fewer cells than its floor (--<tool>_min_cells), or in one of the failures listed in
#     NUMERICAL_FAILURES or raised as NotEstimated below: no score and no call, a warning, the
#     reason in the summary; the other caller still runs;
#   - any other failure fails the task.
#
# Template rule: this file holds no dollar sign and no backslash (chr() gives newline and tab).

import os

# the CPU path is taken exactly when the text of ext.use_gpu is "false"; no device is visible then,
# whatever the machine has
USE_GPU = "${task.ext.use_gpu}" != "false"
if not USE_GPU:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""

import sys

CAPTURE = "${meta.id}"
if USE_GPU:
    import torch

    if not torch.cuda.is_available():
        devices = os.environ.get("CUDA_VISIBLE_DEVICES")
        shown = "not set" if devices is None else f"'{devices}'"
        sys.exit(
            f"SC_DOUBLETSPY: capture {CAPTURE}: no GPU is visible to this task (CUDA_VISIBLE_DEVICES is {shown}); "
            "run it where a GPU is available, or on the CPU with --use_gpu false"
        )

for _variable, _folder in (("NUMBA_CACHE_DIR", ".numba"), ("MPLCONFIGDIR", ".mpl"), ("CUPY_CACHE_DIR", ".cupy")):
    os.environ[_variable] = os.path.join(os.getcwd(), _folder)
    os.makedirs(os.environ[_variable], exist_ok=True)
for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_variable] = "1"

import argparse
import importlib.metadata
import json
import math
import platform
import shlex
import warnings as python_warnings

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp

PREFIX = "${prefix}"
PROCESS = "${task.process}"
ARGS_TEXT = r"""${task.ext.args ?: ''}"""
FILTERED = "${filtered}"

NL, TAB = chr(10), chr(9)
COUNTS = "raw_counts"
COLUMNS = (
    "barcode", "doubletdetection_score", "doubletdetection_call", "solo_or_scrublet_score", "solo_or_scrublet_call",
    "third_caller",
)
# the split and the batches of both trainings of SOLO
TRAIN_SHARE = 0.9
BATCH = 128
# simulated doublets per cell in SOLO's training set (SOLO's own default). A SOLO that stops before
# it has learnt anything, as on small captures, therefore calls every cell a doublet: hence its floor.
SOLO_DOUBLET_RATIO = 2
# The failures of the estimates that come from the numbers of a capture: exception type, a part of
# its message ("" for any). Nothing else is excused: a failure that is not listed fails the task.
NUMERICAL_FAILURES = (
    ("LinAlgError", ""),
    ("ArpackNoConvergence", ""),
    ("ArpackError", ""),
    # weights of the scVI model that became NaN in the training
    ("ValueError", "found invalid values"),
)


class InputError(Exception):
    pass


class NotEstimated(Exception):
    """The caller gives no scores; the reason is also the warning code."""

    def __init__(self, reason, text):
        super().__init__(text)
        self.reason = reason


# -------------------------------------------------------------------------------- options
def number(kind, low, high, text):
    def convert(value):
        try:
            result = kind(value)
        except ValueError:
            result = None
        if result is None or not low <= result <= high:
            raise argparse.ArgumentTypeError(f"{text}; got '{value}'")
        return result

    return convert


def parse_options():
    parser = argparse.ArgumentParser(prog="SC_DOUBLETSPY", add_help=False, allow_abbrev=False)
    whole = number(int, 1, float("inf"), "a whole number above 0 is expected")
    share = number(float, 0, 1, "a number from 0 to 1 is expected")
    parser.add_argument("--seed", type=number(int, 0, 2**31 - 1, "a whole number from 0 to 2147483647 is expected"), default=42)
    parser.add_argument("--doubletdetection_iters", type=number(int, 2, float("inf"), "a whole number above 1 is expected"), default=10)
    parser.add_argument("--doubletdetection_p_thresh", type=share, default=1e-7)
    parser.add_argument("--doubletdetection_voter_thresh", type=share, default=0.9)
    parser.add_argument("--doubletdetection_min_cells", type=whole, default=30)
    parser.add_argument("--scrublet_expected_rate", type=number(float, 1e-6, 0.99, "a number above 0 and below 1 is expected"), default=0.1)
    parser.add_argument("--scrublet_min_cells", type=whole, default=100)
    parser.add_argument("--solo_scvi_epochs", type=whole)
    parser.add_argument("--solo_epochs", type=whole, default=400)
    parser.add_argument("--solo_min_cells", type=whole, default=1000)
    return parser.parse_args(shlex.split(ARGS_TEXT))


# -------------------------------------------------------------------------------- callers
# Each takes the counts (cells x genes, every cell with counts) and the options and returns the
# scores, the calls (True, False, or None for a cell without an answer) and figures for the summary.
def doubletdetection(counts, options):
    from doubletdetection import BoostClassifier

    classifier = BoostClassifier(
        n_iters=options.doubletdetection_iters,
        clustering_algorithm="phenograph",
        clustering_kwargs={"clustering_algo": "leiden", "seed": options.seed},
        random_state=options.seed,
        n_jobs=1,
    )
    classifier.fit(counts)
    labels = classifier.predict(p_thresh=options.doubletdetection_p_thresh, voter_thresh=options.doubletdetection_voter_thresh)
    # masked: a cell that PhenoGraph left outside every cluster in every iteration
    scores = np.ma.filled(np.ma.asarray(classifier.doublet_score(), dtype=float), np.nan)
    calls = [None if math.isnan(label) else bool(label == 1) for label in np.asarray(labels, dtype=float)]
    # no negative zero in the table
    return scores + 0.0, calls, {}


def scrublet(counts, options):
    from scrublet import Scrublet
    from scrublet.helper_functions import pipeline_get_gene_filter, pipeline_normalize

    model = Scrublet(sp.csc_matrix(counts), expected_doublet_rate=options.scrublet_expected_rate, random_state=options.seed)
    # Scrublet's 30 components, or as many as the genes it keeps and the cells allow
    pipeline_normalize(model)
    pipeline_get_gene_filter(model)
    genes = len(model._gene_filter)
    components = min(30, genes - 1, counts.shape[0] - 1)
    if components < 2:
        raise NotEstimated("scrublet_failed", f"Scrublet keeps {genes} variable genes, too few for its principal components")
    scores, calls = model.scrub_doublets(n_prin_comps=components, verbose=False)
    if calls is None:
        raise NotEstimated("scrublet_failed", "Scrublet found no threshold between singlets and doublets in the scores of its simulated doublets")
    figures = {"threshold": round(float(model.threshold_), 6), "genes_used": genes, "components": components}
    return scores, [bool(call) for call in calls], figures


def solo(counts, options):
    import logging

    import scvi
    from scvi.external import SOLO

    scvi.settings.verbosity = logging.ERROR
    logging.getLogger("lightning.pytorch").setLevel(logging.ERROR)
    scvi.settings.seed = options.seed

    class SeededSOLO(SOLO):
        """SOLO simulates its doublets from a fixed seed of its own; here it is --seed."""

        @classmethod
        def create_doublets(cls, adata_manager, doublet_ratio, indices=None, seed=options.seed):
            return super().create_doublets(adata_manager, doublet_ratio, indices=indices, seed=seed)

    split = {
        "train_size": TRAIN_SHARE, "batch_size": BATCH, "datasplitter_kwargs": {"drop_last": True},
        "accelerator": "gpu", "devices": 1, "enable_progress_bar": False,
    }
    cells = anndata.AnnData(X=counts)
    cells.obs_names = [str(i) for i in range(counts.shape[0])]
    scvi.model.SCVI.setup_anndata(cells)
    model = scvi.model.SCVI(cells)
    model.train(max_epochs=options.solo_scvi_epochs, **split)
    classifier = SeededSOLO.from_scvi_model(model, doublet_ratio=SOLO_DOUBLET_RATIO)
    classifier.train(max_epochs=options.solo_epochs, **split)
    for name, trained in (("scVI", model), ("SOLO", classifier)):
        if trained.trainer.global_step == 0:
            raise NotEstimated("solo_failed", f"the training cells of {name} do not fill one batch of {BATCH}")
    with python_warnings.catch_warnings():
        python_warnings.simplefilter("ignore")
        predicted = classifier.predict().loc[cells.obs_names]
    scores = predicted["doublet"].to_numpy(dtype=float)
    if not np.isfinite(scores).all():
        raise NotEstimated("solo_failed", "SOLO gave scores that are not finite")
    validation_loss = float(classifier.history["validation_loss"].astype(float).min().iloc[0])
    figures = {
        "threshold": 0.5,
        "scvi_training_cells": len(model.train_indices),
        "scvi_steps": model.trainer.global_step,
        "solo_training_cells": len(classifier.train_indices),
        "solo_steps": classifier.trainer.global_step,
        "solo_validation_loss": round(validation_loss, 6),
        "gpu_memory_mb": round(torch.cuda.max_memory_reserved() / 1e6),
    }
    return scores, [bool(score > 0.5) for score in scores], figures


def caller_options(name, options):
    names = [key for key in vars(options) if key.startswith(name + "_")]
    return {key[len(name) + 1:]: getattr(options, key) for key in names}


def run_caller(name, function, counts, counted, options, warnings):
    """The scores and calls of all cells, and the entry of the caller in the summary."""
    settings = caller_options(name, options)
    scores, calls = np.full(counted.size, np.nan), [None] * counted.size
    entry = {"skipped": False, "skip_reason": None, "message": None, "settings": settings, "expected_rate": None}
    if name == "scrublet":
        entry["expected_rate"] = settings.pop("expected_rate")
    entry.update(doublets=None, doublet_rate=None, cells_not_scored=counted.size)
    if counted.size == 0:
        entry.update(skipped=True, skip_reason="no_called_cells")
        return scores, calls, entry
    try:
        if counts.shape[0] < settings["min_cells"]:
            raise NotEstimated(
                "too_few_called_cells",
                f"{counts.shape[0]} called cells with counts; --{name}_min_cells asks for {settings['min_cells']}",
            )
        try:
            found, called, figures = function(counts, options)
        except Exception as error:
            if any(k.__name__ == kind for k in type(error).__mro__ for kind, text in NUMERICAL_FAILURES if text in str(error)):
                raise NotEstimated(f"{name}_failed", f"{type(error).__name__}: {(str(error).splitlines() or [''])[0]}") from error
            raise
    except NotEstimated as reason:
        entry.update(skipped=True, skip_reason=reason.reason, message=str(reason))
        warnings.append(f"{reason.reason}:{name}" if reason.reason == "too_few_called_cells" else reason.reason)
        return scores, calls, entry
    rows = np.flatnonzero(counted)
    scores[rows] = found
    for row, call in zip(rows, called):
        calls[row] = call
    doublets = sum(call is True for call in calls)
    unanswered = sum(call is None for call in called)
    if unanswered:
        warnings.append(f"cells_not_scored:{name}")
    if doublets > rows.size / 2:
        warnings.append(f"most_cells_called:{name}")
    entry.update(
        doublets=doublets, doublet_rate=round(doublets / rows.size, 6), cells_not_scored=counted.size - rows.size + unanswered, **figures
    )
    return scores, calls, entry


# ------------------------------------------------------------------------------------ main
def read_counts():
    try:
        adata = anndata.read_h5ad(FILTERED)
    except Exception as error:
        raise InputError(f"the filtered object ({FILTERED}) cannot be read as .h5ad: {error}") from error
    if COUNTS not in adata.layers:
        raise InputError(f"the filtered object ({FILTERED}) has no layer '{COUNTS}'")
    return sp.csr_matrix(adata.layers[COUNTS]), list(adata.obs_names)


def table_text(scores, calls):
    """Score and call as text; empty for a cell without an answer."""
    return [
        ("" if call is None else repr(float(score)), "" if call is None else ("doublet" if call else "singlet"))
        for score, call in zip(scores, calls)
    ]


def main():
    options = parse_options()
    counts, barcodes = read_counts()
    counted = np.asarray(counts.sum(axis=1)).ravel() > 0
    # an empty capture is below the floor as well; no caller runs on it, so none is replaced
    third = "solo" if USE_GPU and counted.sum() >= options.solo_min_cells else "scrublet"
    print(f"SC_DOUBLETSPY: DoubletDetection and {third}; CUDA_VISIBLE_DEVICES is {os.environ.get('CUDA_VISIBLE_DEVICES')!r}")
    warnings = []
    if not barcodes:
        warnings.append("no_called_cells")
    elif third == "scrublet":
        warnings.append("solo_low_cells_fallback_scrublet" if USE_GPU else "solo_cpu_fallback_scrublet")
    if not counted.all():
        warnings.append("cells_without_counts")

    columns, callers = [], {}
    third_function = {"solo": solo, "scrublet": scrublet}[third]
    for name, function in (("doubletdetection", doubletdetection), (third, third_function)):
        scores, calls, callers[name] = run_caller(name, function, counts[counted], counted, options, warnings)
        columns.append(table_text(scores, calls))

    with open(f"{PREFIX}.doubletspy.tsv", "w", encoding="utf-8") as handle:
        handle.write(TAB.join(COLUMNS) + NL)
        for barcode, first, second in zip(barcodes, *columns):
            handle.write(TAB.join((barcode, *first, *second, third)) + NL)

    skipped = [entry["skip_reason"] for entry in callers.values() if entry["skipped"]]
    summary = {
        "capture_id": CAPTURE,
        # true when neither caller ran
        "skipped": len(skipped) == len(callers),
        "skip_reason": skipped[0] if len(skipped) == len(callers) and len(set(skipped)) == 1 else None,
        "seed": options.seed,
        "device": "gpu" if USE_GPU else "cpu",
        "third_caller": third,
        "solo_min_cells": options.solo_min_cells,
        "cells": len(barcodes),
        "genes": counts.shape[1],
        "callers": callers,
        "warnings": warnings,
    }
    with open(f"{PREFIX}.doubletspy_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)
        handle.write(NL)
    for code in warnings:
        print(f"SC_DOUBLETSPY WARNING: capture {CAPTURE}: {code}", file=sys.stderr)

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write(f'"{PROCESS}":{NL}    python: {platform.python_version()}{NL}')
        for tool, package in (
            ("doubletdetection", "doubletdetection"), ("phenograph", "PhenoGraph"), ("scvi-tools", "scvi-tools"),
            ("scrublet", "scrublet"), ("pytorch", "torch"), ("anndata", "anndata"),
        ):
            handle.write(f"    {tool}: {importlib.metadata.version(package)}{NL}")


if __name__ == "__main__":
    try:
        main()
    except InputError as problem:
        sys.exit(f"SC_DOUBLETSPY: capture {CAPTURE}: {problem}")
    except Exception as problem:
        if USE_GPU and isinstance(problem, torch.OutOfMemoryError):
            sys.exit(
                f"SC_DOUBLETSPY: capture {CAPTURE}: SOLO ran out of GPU memory; use a GPU with more free memory, "
                "or run on the CPU with --use_gpu false"
            )
        raise
