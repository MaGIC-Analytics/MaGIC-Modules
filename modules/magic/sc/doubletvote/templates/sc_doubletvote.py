#!/usr/bin/env python3
# SC_DOUBLETVOTE (magic): the doublet calls of one capture joined and counted. Reads the tables and
# summaries of SC_SCDBLFINDER and SC_DOUBLETSPY and writes <prefix>.doublets.tsv, one row per called
# cell with the score and call of each of the three callers, the votes and the consensus, and
# <prefix>.doublet_summary.json. Scores are copied as text, and nothing is filtered.
#
# A cell is a consensus doublet with two votes or more, whatever the number of callers that ran: with
# two of them, both must agree. A caller that did not run, or gave no answer for a cell, gives no
# vote. With fewer than two callers no cell can be a consensus doublet, which the warning
# fewer_than_two_doublet_callers says. Votes and consensus are never empty.
#
# Tables that do not list the same cells fail the task: a missing cell is never read as a singlet.
#
# Template rule: this file holds no dollar sign and no backslash (chr() gives newline and tab).

import argparse
import csv
import json
import platform
import shlex
import sys

CAPTURE = "${meta.id}"
PREFIX = "${prefix}"
PROCESS = "${task.process}"
ARGS_TEXT = r"""${task.ext.args ?: ''}"""
FILES = {
    "scdblfinder": ("${scdblfinder}", "${scdblfinder_summary}"),
    "doubletspy": ("${doubletspy}", "${doubletspy_summary}"),
}

NL, TAB = chr(10), chr(9)
VOTES_NEEDED = 2
THIRD_CALLERS = ("solo", "scrublet")
# the columns of a caller in the tables
COLUMNS = {"scdblfinder": "scdblfinder", "doubletdetection": "doubletdetection", "solo": "solo_or_scrublet", "scrublet": "solo_or_scrublet"}
TABLES = {
    "scdblfinder": ["barcode", "scdblfinder_score", "scdblfinder_call"],
    "doubletspy": [
        "barcode", "doubletdetection_score", "doubletdetection_call", "solo_or_scrublet_score", "solo_or_scrublet_call",
        "third_caller",
    ],
}
HEADER = TABLES["scdblfinder"] + TABLES["doubletspy"][1:] + ["doublet_votes", "doublet_consensus"]


class InputError(Exception):
    pass


def parse_options():
    def rate(value):
        try:
            result = float(value)
        except ValueError:
            result = -1.0
        if not 0 <= result <= 1:
            raise argparse.ArgumentTypeError(f"a number from 0 to 1 is expected; got '{value}'")
        return result

    parser = argparse.ArgumentParser(prog="SC_DOUBLETVOTE", add_help=False, allow_abbrev=False)
    parser.add_argument("--dbr_per1k", type=rate, default=0.008)
    return parser.parse_args(shlex.split(ARGS_TEXT))


def read_table(name):
    """The rows of a table by barcode, in its order."""
    path = FILES[name][0]
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter=TAB, quoting=csv.QUOTE_NONE)
        header = next(reader, [])
        if header != TABLES[name]:
            raise InputError(f"the {name} table ({path}) does not have the columns {', '.join(TABLES[name])}")
        rows = {}
        for row in reader:
            if len(row) != len(header):
                raise InputError(f"the {name} table ({path}) has a row with {len(row)} fields; {len(header)} are expected")
            record = dict(zip(header, row))
            if record["barcode"] in rows:
                raise InputError(f"the {name} table ({path}) lists the barcode {record['barcode']} twice")
            for column in header:
                if column.endswith("_call") and record[column] not in ("doublet", "singlet", ""):
                    raise InputError(f"the {name} table ({path}) has the call '{record[column]}' in {column}")
            rows[record["barcode"]] = record
    return rows


def read_summary(name):
    path = FILES[name][1]
    with open(path, encoding="utf-8") as handle:
        summary = json.load(handle)
    if summary["capture_id"] != CAPTURE:
        raise InputError(f"the {name} summary ({path}) belongs to the capture {summary['capture_id']}")
    return summary


def same_cells(first, second):
    for name, lacking in (("doubletspy", first.keys() - second.keys()), ("scdblfinder", second.keys() - first.keys())):
        if lacking:
            shown = ", ".join(sorted(lacking)[:3])
            raise InputError(f"{len(lacking)} barcodes are missing from the {name} table, for example {shown}")


def main():
    options = parse_options()
    tables = {name: read_table(name) for name in FILES}
    summaries = {name: read_summary(name) for name in FILES}
    same_cells(tables["scdblfinder"], tables["doubletspy"])
    third = summaries["doubletspy"]["third_caller"]
    if third not in THIRD_CALLERS:
        raise InputError(f"the doubletspy summary names the third caller '{third}'; {' or '.join(THIRD_CALLERS)} is expected")
    entries = {**summaries["scdblfinder"]["callers"], **summaries["doubletspy"]["callers"]}
    names = ("scdblfinder", "doubletdetection", third)
    if set(entries) != set(names):
        raise InputError(f"the summaries hold the callers {', '.join(sorted(entries))}; {', '.join(names)} are expected")

    cells = [{**row, **tables["doubletspy"][barcode]} for barcode, row in tables["scdblfinder"].items()]
    for name, summary in summaries.items():
        if summary["cells"] != len(cells):
            raise InputError(f"the {name} summary counts {summary['cells']} cells, its table {len(cells)}")
    if any(cell["third_caller"] != third for cell in cells):
        raise InputError(f"the doubletspy table does not name {third} as the third caller in every row")

    ran = [name for name in names if not entries[name]["skipped"]]
    calls = {name: [cell[COLUMNS[name] + "_call"] for cell in cells] for name in names}
    for name in names:
        if name not in ran and any(calls[name]):
            raise InputError(f"{name} has calls in its table, but its summary says that it did not run")
    callers = {}
    for name in names:
        doublets, scored = calls[name].count("doublet"), len(cells) - calls[name].count("")
        if name in ran and doublets != entries[name]["doublets"]:
            raise InputError(f"{name} calls {doublets} doublets in its table and {entries[name]['doublets']} in its summary")
        callers[name] = {
            "skipped": name not in ran,
            "skip_reason": entries[name]["skip_reason"],
            "doublets": doublets if name in ran else None,
            "doublet_rate": round(doublets / scored, 6) if name in ran and scored else None,
            "cells_not_scored": len(cells) - scored,
            "expected_rate": entries[name]["expected_rate"],
        }

    warnings = list(dict.fromkeys(summaries["scdblfinder"]["warnings"] + summaries["doubletspy"]["warnings"]))
    if cells and len(ran) < VOTES_NEEDED:
        warnings.append("fewer_than_two_doublet_callers")
    votes_of_cells = []
    with open(f"{PREFIX}.doublets.tsv", "w", encoding="utf-8") as handle:
        handle.write(TAB.join(HEADER) + NL)
        for i, cell in enumerate(cells):
            votes = sum(calls[name][i] == "doublet" for name in names)
            votes_of_cells.append(votes)
            consensus = "true" if votes >= VOTES_NEEDED else "false"
            handle.write(TAB.join([cell[column] for column in HEADER[:-2]] + [str(votes), consensus]) + NL)

    doublets = sum(votes >= VOTES_NEEDED for votes in votes_of_cells)
    summary = {
        "capture_id": CAPTURE,
        "skipped": not cells,
        "skip_reason": None if cells else "no_called_cells",
        "third_caller": third,
        "solo_min_cells": summaries["doubletspy"]["solo_min_cells"],
        "device": summaries["doubletspy"]["device"],
        "cells": len(cells),
        "callers": callers,
        "cells_by_votes": {str(n): votes_of_cells.count(n) for n in range(len(names) + 1)},
        "consensus": {
            "votes_needed": VOTES_NEEDED,
            "callers_that_ran": len(ran),
            "doublets": doublets,
            "doublet_rate": round(doublets / len(cells), 6),
        } if cells else None,
        "expected_rate_per_1000_cells": options.dbr_per1k,
        "expected_rate": round(min(1.0, options.dbr_per1k * len(cells) / 1000), 6) if cells else None,
        "warnings": warnings,
    }
    with open(f"{PREFIX}.doublet_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)
        handle.write(NL)
    for code in warnings:
        print(f"SC_DOUBLETVOTE WARNING: capture {CAPTURE}: {code}", file=sys.stderr)

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write(f'"{PROCESS}":{NL}    python: {platform.python_version()}{NL}')


if __name__ == "__main__":
    try:
        main()
    except InputError as problem:
        sys.exit(f"SC_DOUBLETVOTE: capture {CAPTURE}: {problem}")
