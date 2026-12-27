#!/usr/bin/env python3
# SC_CELLBENDER (magic): CellBender's remove-background on one capture. It trains on the
# unfiltered object and writes the denoised counts of the called cells, and nothing else, to
# <prefix>.denoised.h5ad (the barcodes and genes of the filtered object, in its order), with
# <prefix>.ambient_summary.json, CellBender's own HTML report and its log. The input objects are
# only read.
#
# CellBender is given: --expected-cells, the number of called cells; --total-droplets-included,
# those cells plus half of the other barcodes above the low-count threshold, at most 20,000 of
# them (the number of empty droplets CellBender itself adds to a given cell number), so that
# as many surely empty droplets stay beyond it; both can be set in ext.args.
#
# The command line of CellBender has no seed: its random number generators start from a constant
# of the package, which this script sets to --seed before CellBender starts.
#
# Template rule: this file holds no dollar sign and no backslash (chr() gives the newline).

import os

# the CPU path is taken exactly when the text of ext.use_gpu is "false"; no device is visible to
# this process or to CellBender then, whatever the machine has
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
            f"SC_CELLBENDER: capture {CAPTURE}: no GPU is visible to this task (CUDA_VISIBLE_DEVICES is {shown}); "
            "run it where a GPU is available, or on the CPU with --use_gpu false"
        )

# CellBender writes its report by running a notebook: without writable folders for Jupyter,
# IPython and Matplotlib the report is left out
for _variable, _folder in (
    ("MPLCONFIGDIR", ".mpl"),
    ("JUPYTER_CONFIG_DIR", ".jupyter"),
    ("JUPYTER_DATA_DIR", ".jupyter/data"),
    ("JUPYTER_RUNTIME_DIR", ".jupyter/runtime"),
    ("IPYTHONDIR", ".ipython"),
    ("NUMBA_CACHE_DIR", ".numba"),
):
    os.environ[_variable] = os.path.join(os.getcwd(), _folder)
    os.makedirs(os.environ[_variable], exist_ok=True)

import argparse
import collections
import importlib.metadata
import json
import platform
import shlex
import shutil
import subprocess

import anndata
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from cellbender.remove_background import consts

PREFIX = "${prefix}"
PROCESS = "${task.process}"
ARGS_TEXT = r"""${task.ext.args ?: ''}"""
FILTERED = "${filtered}"
UNFILTERED = "${unfiltered}"
CPUS = "${task.cpus}"

NL = chr(10)
COUNTS = "raw_counts"
TOP_GENES = 20
# what this script gives CellBender itself
OWN_OPTIONS = ("--input", "--output", "--cuda", "--cpu-threads", "--checkpoint", "--force-use-checkpoint", "--truth")
RUNNER = NL.join(
    (
        "import sys",
        "from cellbender.remove_background import consts",
        "consts.RANDOM_SEED = int(sys.argv[1])",
        "from cellbender.base_cli import main",
        "sys.argv = ['cellbender'] + sys.argv[2:]",
        "main()",
    )
)


class InputError(Exception):
    pass


def fail(text):
    raise InputError(text)


# -------------------------------------------------------------------------------- options
def number(kind, low, high, text):
    def convert(value):
        try:
            result = kind(value)
        except ValueError:
            result = None
        if result is None or not low <= result < high:
            raise argparse.ArgumentTypeError(f"{text}; got '{value}'")
        return result

    return convert


def parse_options():
    parser = argparse.ArgumentParser(prog="SC_CELLBENDER", add_help=False, allow_abbrev=False)
    whole = number(int, 1, float("inf"), "a whole number above 0 is expected")
    parser.add_argument("--fpr", type=number(float, 0, 1, "a number from 0 to below 1 is expected"), default=0.01)
    parser.add_argument("--epochs", type=whole, default=150)
    parser.add_argument("--seed", type=number(int, 0, 2**32, "a whole number from 0 to 4294967295 is expected"), default=42)
    parser.add_argument("--expected-cells", type=whole)
    parser.add_argument("--total-droplets-included", type=whole)
    parser.add_argument("--low-count-threshold", type=number(int, 0, float("inf"), "a whole number is expected"))
    parser.add_argument("--cellbender_use_called_cells", choices=("true", "false"), default="true")
    options, others = parser.parse_known_args(shlex.split(ARGS_TEXT))
    refused = [o for o in others if o.split("=")[0] in OWN_OPTIONS]
    if refused:
        fail(f"{', '.join(refused)} cannot be given in ext.args: the module sets it")
    return options, others


# -------------------------------------------------------------------------------- objects
def read_object(path, label):
    try:
        adata = anndata.read_h5ad(path)
    except Exception as error:
        fail(f"the {label} object ({path}) cannot be read as .h5ad: {error}")
    if COUNTS not in adata.layers:
        fail(f"the {label} object ({path}) has no layer '{COUNTS}'")
    return adata


def same_matrix(a, b):
    return a.shape == b.shape and (sp.csr_matrix(a) != sp.csr_matrix(b)).nnz == 0


def write_carrier(matrix, barcodes, genes):
    """The denoised counts and the two indexes, nothing else."""
    carrier = anndata.AnnData(X=matrix, obs=pd.DataFrame(index=barcodes), var=pd.DataFrame(index=genes))
    carrier.write_h5ad(f"{PREFIX}.denoised.h5ad", compression="gzip")


def row_sums(matrix):
    return np.asarray(matrix.sum(axis=1), dtype=np.float64).ravel()


def removal_figures(raw, denoised, var):
    """What the carrier changed, measured on the matrix it holds."""
    before, after = row_sums(raw), row_sums(denoised)
    counted = before > 0
    per_cell = (before[counted] - after[counted]) / before[counted]
    gene_before = np.asarray(raw.sum(axis=0), dtype=np.float64).ravel()
    gene_removed = gene_before - np.asarray(denoised.sum(axis=0), dtype=np.float64).ravel()
    order = [i for i in np.argsort(-gene_removed, kind="stable")[:TOP_GENES] if gene_removed[i] > 0]
    symbols = var["gene_symbol"].astype(object) if "gene_symbol" in var else pd.Series(var.index, index=var.index)
    excess = sp.csr_matrix(denoised, dtype=np.float64) - sp.csr_matrix(raw, dtype=np.float64)
    above = excess.data[excess.data > 0]
    total, removed = float(before.sum()), float(before.sum() - after.sum())
    return {
        "counts_before": round(total, 3),
        "counts_after": round(float(after.sum()), 3),
        "fraction_removed": round(removed / total, 6) if total else None,
        "fraction_removed_per_cell": {
            "min": round(float(per_cell.min()), 6),
            "median": round(float(np.median(per_cell)), 6),
            "max": round(float(per_cell.max()), 6),
        } if per_cell.size else None,
        "entries_above_raw": int(above.size),
        "largest_excess": round(float(above.max()), 6) if above.size else 0.0,
        "is_integer": bool(np.all(denoised.data == np.round(denoised.data))),
        "top_removed_genes": [
            {
                "gene_id": str(var.index[i]),
                "gene_symbol": str(symbols.iloc[i]),
                "counts_before": round(float(gene_before[i]), 3),
                "counts_removed": round(float(gene_removed[i]), 3),
                "fraction_removed": round(float(gene_removed[i] / gene_before[i]), 6),
            }
            for i in order
        ],
    }


# ------------------------------------------------------------------------------ CellBender
def droplet_numbers(options, called, totals):
    """--expected-cells and --total-droplets-included, given or derived from the capture."""
    threshold = consts.LOW_UMI_CUTOFF if options.low_count_threshold is None else options.low_count_threshold
    expected = options.expected_cells or called
    candidates = int((totals > threshold).sum())
    empties = candidates - expected
    if empties < 2:
        fail(
            f"the unfiltered object has {candidates} barcodes with more than {threshold} counts for {expected} expected "
            "cells, so CellBender would have no empty droplets to learn the background from; "
            "a lower --low-count-threshold in ext.args admits emptier droplets"
        )
    total = options.total_droplets_included or expected + min(consts.NUM_EMPTIES_INCREMENT, empties // 2)
    if not expected < total < totals.size:
        fail(
            f"--total-droplets-included ({total}) must lie between the expected cells ({expected}) and "
            f"the number of barcodes in the unfiltered object ({totals.size})"
        )
    return expected, total, threshold, candidates


def run_cellbender(options, others, expected, total, candidates):
    """Runs remove-background in the folder cellbender/ and returns that folder."""
    folder = "cellbender"
    os.makedirs(folder, exist_ok=True)
    command = ["remove-background", "--input", os.path.abspath(UNFILTERED), "--output", "output.h5"]
    command += ["--fpr", str(options.fpr), "--epochs", str(options.epochs)]
    command += ["--expected-cells", str(expected), "--total-droplets-included", str(total)]
    if options.low_count_threshold is not None:
        command += ["--low-count-threshold", str(options.low_count_threshold)]
    command += ["--cuda"] if USE_GPU else ["--cpu-threads", CPUS]
    command += others
    process = subprocess.Popen(
        [sys.executable, "-c", RUNNER, str(options.seed)] + command,
        cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace",
    )
    tail = collections.deque(maxlen=200)
    for line in process.stdout:
        sys.stdout.write(line)
        sys.stdout.flush()
        tail.append(line.strip())
    status = process.wait()
    if status == 0 and os.path.exists(os.path.join(folder, "output.h5")):
        return folder
    if USE_GPU and any("out of memory" in line for line in tail):
        fail(
            "CellBender ran out of GPU memory; use a GPU with more free memory, give a smaller "
            "--posterior-batch-size in ext.args (default 128), or run on the CPU with --use_gpu false"
        )
    if status in (-9, 137):
        fail("CellBender was killed by the system (signal 9), most likely because the task ran out of memory")
    last = next((line for line in reversed(tail) if line), "no message")
    hint = ""
    if total > candidates:
        hint = (
            f"; --total-droplets-included ({total}) lies beyond the {candidates} barcodes above the low-count "
            "threshold, which leaves no surely empty droplet: give a smaller number"
        )
    fail(f"CellBender ended with exit status {status}: {last}{hint}")


def read_output(path):
    """CellBender's output matrix (Cell Ranger layout) as barcodes x genes, with both indexes."""
    with h5py.File(path, "r") as h5:
        m = h5["matrix"]
        shape = tuple(int(n) for n in m["shape"][()])
        matrix = sp.csc_matrix((m["data"][()], m["indices"][()], m["indptr"][()]), shape=shape).T.tocsr()
        barcodes = [b.decode() for b in m["barcodes"][()]]
        genes = [g.decode() for g in m["features/id"][()]]
    return matrix, barcodes, genes


# ------------------------------------------------------------------------------------ main
def main():
    options, others = parse_options()
    filtered = read_object(FILTERED, "filtered")
    warnings = []
    summary = {
        "capture_id": CAPTURE,
        "method": "cellbender",
        "skipped": False,
        "skip_reason": None,
        "seed": options.seed,
        "settings": {
            "fpr": options.fpr,
            "epochs": options.epochs,
            "expected_cells": options.expected_cells,
            "total_droplets_included": options.total_droplets_included,
            "low_count_threshold": options.low_count_threshold,
            "use_called_cells": options.cellbender_use_called_cells == "true",
            "device": "gpu" if USE_GPU else "cpu",
            "cpu_threads": None if USE_GPU else int(CPUS),
            "other_options": others,
        },
        "estimate": None,
        "cells": filtered.n_obs,
        "genes": filtered.n_vars,
    }

    if filtered.n_obs == 0:
        raw = denoised = sp.csr_matrix((0, filtered.n_vars), dtype=np.int32)
        barcodes = filtered.obs_names
        summary["skipped"], summary["skip_reason"] = True, "no_called_cells"
        warnings.append("no_called_cells")
    else:
        if not UNFILTERED:
            fail(
                "CellBender needs the unfiltered object (every barcode, empty droplets included), and "
                "this capture has none; choose another ambient method for it"
            )
        unfiltered = read_object(UNFILTERED, "unfiltered")
        counts = sp.csr_matrix(unfiltered.layers[COUNTS])
        if list(unfiltered.var_names) != list(filtered.var_names):
            fail("the filtered and the unfiltered object do not have the same genes in the same order")
        # CellBender reads X
        if not same_matrix(unfiltered.X, counts):
            fail(f"X of the unfiltered object is not its layer '{COUNTS}'")
        rows = unfiltered.obs_names.get_indexer(filtered.obs_names)
        if (rows < 0).any() or not same_matrix(counts[rows], filtered.layers[COUNTS]):
            fail("the called cells of the filtered object are not in the unfiltered object with the same counts")

        expected, total, threshold, candidates = droplet_numbers(options, filtered.n_obs, row_sums(counts))
        summary["settings"].update(
            expected_cells=expected, total_droplets_included=total, low_count_threshold=threshold
        )
        folder = run_cellbender(options, others, expected, total, candidates)
        output, output_barcodes, output_genes = read_output(os.path.join(folder, "output.h5"))
        if output_barcodes != list(unfiltered.obs_names) or output_genes != list(unfiltered.var_names):
            fail("CellBender's output does not have the barcodes and genes of its input")
        with open(os.path.join(folder, "output_cell_barcodes.csv"), encoding="utf-8") as handle:
            own_cells = [line.strip() for line in handle if line.strip()]
        if options.cellbender_use_called_cells == "false":
            rows = np.sort(unfiltered.obs_names.get_indexer(own_cells))
        barcodes = unfiltered.obs_names[rows]
        raw, denoised = counts[rows], output[rows]
        denoised.eliminate_zeros()
        denoised.sort_indices()

        # CellBender gives a droplet it takes for empty no counts at all
        emptied = int(((row_sums(raw) > 0) & (row_sums(denoised) == 0)).sum())
        if emptied:
            warnings.append("called_cells_emptied")
        summary["cells"] = len(rows)
        summary["estimate"] = {"cells_found_by_cellbender": len(own_cells), "called_cells_emptied": emptied}

        shutil.copyfile(os.path.join(folder, "output.log"), f"{PREFIX}.cellbender.log")
        report = os.path.join(folder, "output_report.html")
        if os.path.exists(report):
            shutil.copyfile(report, f"{PREFIX}.cellbender_report.html")
        else:
            warnings.append("cellbender_report_missing")

    write_carrier(denoised, barcodes, filtered.var_names)
    summary.update(removal_figures(raw, denoised, filtered.var))
    summary["warnings"] = warnings
    with open(f"{PREFIX}.ambient_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)
        handle.write(NL)
    for code in warnings:
        print(f"SC_CELLBENDER WARNING: capture {CAPTURE}: {code}", file=sys.stderr)

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write(f'"{PROCESS}":' + NL)
        handle.write(f"    python: {platform.python_version()}" + NL)
        for name, package in (("cellbender", "cellbender"), ("pytorch", "torch"), ("anndata", "anndata")):
            handle.write(f"    {name}: {importlib.metadata.version(package)}" + NL)


try:
    main()
except InputError as error:
    sys.exit(f"SC_CELLBENDER: capture {CAPTURE}: {error}")
